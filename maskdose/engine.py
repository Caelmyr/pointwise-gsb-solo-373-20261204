import numpy as np
from scipy.ndimage import gaussian_filter, label
from dataclasses import replace
from .model import (Recipe, Invalid, number, decode, expose, cd, geometry,
                    contour_compare, mask_rules, line_profile,
                    parse_endpoint_pairs, endpoint_relations)

def focus_dose_window(mask, support, recipe, *, row, dose_low, dose_high, focus_max,
                      required_cd_nm, cd_tolerance_nm, endpoint_pairs=None):
    """The existing seven-focus x nineteen-dose CD scan plus pointwise endpoint truth.

    This is the single implementation used by the web operation, saved findings,
    reproduction and the offline synthesis driver, so the archived scan and the
    standalone CSV can never drift apart. Endpoint relations are recomputed on
    every one of the 133 developed rasters with four-neighbour labeling.
    """
    focus_values = np.linspace(-focus_max, focus_max, 7)
    dose_values = np.linspace(dose_low, dose_high, 19)
    pairs = endpoint_pairs or []
    rows = []
    accepted = np.zeros((7, 19), float)
    endpoint_grid = np.zeros((7, 19), float)
    usable_grid = np.zeros((7, 19), float)
    for iy, focus in enumerate(focus_values):
        for ix, dose in enumerate(dose_values):
            trial = replace(recipe, dose=float(dose), focus_nm=float(focus))
            developed = expose(mask, support, trial)
            section = cd(developed['resist'], developed['support'], row, recipe.pitch_nm)
            segments = [v for v in section['segments'] if v['bounded']]
            widths = [v['width_nm'] for v in segments]
            # Normal scalar CD control chart: the selected section is a
            # process metrology criterion, not an electrical connectivity certificate.
            closest = min(segments, key=lambda s: abs(s['width_nm']-required_cd_nm)) if segments else None
            passed = closest is not None and abs(closest['width_nm']-required_cd_nm) <= cd_tolerance_nm
            accepted[iy, ix] = passed
            rowdoc = {'dose': float(dose), 'focus_nm': float(focus),
                      'observed_cd_nm': closest['width_nm'] if closest else None,
                      'cd_segments_nm': [float(w) for w in widths],
                      'cd_accepted': bool(passed),
                      'fully_bounded_segments': len(segments)}
            if pairs:
                checks, _ = endpoint_relations(developed['resist'], developed['support'], pairs)
                ep_met = all(c['requirement_met'] for c in checks)
                usable = bool(passed and ep_met)
                endpoint_grid[iy, ix] = ep_met
                usable_grid[iy, ix] = usable
                rowdoc['endpoint_all_met'] = bool(ep_met)
                rowdoc['usable'] = usable
                for c in checks:
                    i = c['pair_index']
                    tag = f'ep{i}_{c["relation"]}'
                    rowdoc[f'{tag}_connected'] = c['connected']
                    rowdoc[f'{tag}_met'] = c['requirement_met']
                    rowdoc[f'{tag}_same_component'] = c['same_component']
                    rowdoc[f'{tag}_a_open'] = c['a_open']
                    rowdoc[f'{tag}_b_open'] = c['b_open']
            rows.append(rowdoc)
    return {'rows': rows, 'focus_values': focus_values.tolist(), 'dose_values': dose_values.tolist(),
            'cd_grid': accepted, 'endpoint_grid': endpoint_grid if pairs else None,
            'usable_grid': usable_grid if pairs else None}

OPERATIONS = {
 'native':('Original mask transmission','mask'),
 'aerial':('Optical aerial image','mask'),
 'latent':('Exposure and latent dose','mask'),
 'resist':('Developed resist opening','mask'),
 'cd':('Physical critical-dimension section','mask'),
 'contour':('Target contour displacement','mask'),
 'window':('Focus–exposure CD window','mask'),
 'rules':('Mask writer feature screen','mask'),
 'micrograph':('Independent developed-image comparison','mask'),
 'psf':('Measured optical spot profile','psf'),
 'profile':('Source-linked process section','mask'),
 'objects':('Developed component measurements','mask'),
}

def calculate(library, source_id, operation, params, comparison_id=None):
    if operation not in OPERATIONS:
        raise Invalid('Select a supported operation')
    source=library.source(source_id)
    raw=library.bytes(source_id)
    mask,support=decode(raw)
    recipe=Recipe.read({'pitch_nm':source['pitch'],**params})
    planes={}
    units={}
    table=[]
    report={'operation':operation,'source_name':source['name'],'source_sha256':source['sha'],
            'model':'Gaussian incoherent PSF / threshold resist teaching surrogate',
            'pitch_nm':recipe.pitch_nm,'recipe':recipe.json(),
            'scope':'two-dimensional relative exposure, not a calibrated wafer fabrication prediction'}
    if operation=='psf':
        weight=np.maximum(mask-float(np.quantile(mask[support],.1)),0)*support
        total=float(weight.sum())
        if total<=0:
            raise Invalid('No supported spot signal')
        yy,xx=np.indices(mask.shape)
        x=float((weight*xx).sum()/total);y=float((weight*yy).sum()/total)
        sx=float(np.sqrt((weight*(xx-x)**2).sum()/total))
        sy=float(np.sqrt((weight*(yy-y)**2).sum()/total))
        report.update(centroid_px=[x,y],sigma_x_px=sx,sigma_y_px=sy,sigma_mean_px=(sx+sy)/2,
                      spot_signal=total,warning='Single isolated spot; background is supported 10th percentile')
        planes={'spot_signal':weight/max(1e-12,weight.max())}
    elif operation=='native':
        planes={'mask_transmission':mask}
        report.update(supported_pixels=int(support.sum()),native_shape=list(mask.shape),
                      opaque_pixels=int(((mask<.5)&support).sum()),clear_pixels=int(((mask>=.5)&support).sum()),
                      gray_pixels=int(((mask>0)&(mask<1)&support).sum()))
    else:
        result=expose(mask,support,recipe)
        valid=result['support']
        if operation in ('aerial','latent','resist'):
            planes={operation:result[operation]}
            support=valid
            report.update(supported_pixels=int(valid.sum()),optical_sigma_px=recipe.optical_sigma)
            if operation=='resist':
                report['opening'],_=geometry(result['resist'],valid,recipe.pitch_nm)
        elif operation=='cd':
            report['section']=cd(result['resist'],valid,params.get('row',mask.shape[0]//2),recipe.pitch_nm)
            table=report['section']['segments']
            planes={'resist':result['resist']}
            support=valid
        elif operation=='objects':
            measured,labels=geometry(result['resist'],valid,recipe.pitch_nm)
            report.update(measured)
            table=measured['objects']
            planes={'component_labels':labels.astype(float)}
            units={'component_labels':'integer object label'}
            support=valid
        elif operation in ('contour','micrograph'):
            if not comparison_id:
                raise Invalid('Select a separate target or independent micrograph')
            other=library.source(comparison_id)
            expected_role='target' if operation=='contour' else 'micrograph'
            if other['role']!=expected_role:
                raise Invalid(f'The comparison must have role {expected_role}')
            target,target_support=decode(library.bytes(comparison_id))
            if target.shape!=mask.shape or abs(other['pitch']-recipe.pitch_nm)>1e-9:
                raise Invalid('Comparison needs the same physical grid and pitch')
            support=valid&target_support
            report['comparison']=other
            report['comparison_result'],overlay,signed=contour_compare(result['resist'],target>=.5,support,recipe.pitch_nm)
            planes={'difference':overlay,'edge_signed_distance_nm':signed,'resist':result['resist']}
            units={'edge_signed_distance_nm':'nm'}
            if operation=='micrograph':
                report['interpretation']='Independent raster occupancy comparison; no hidden etch or SEM instrument inference'
        elif operation=='rules':
            width=number(params.get('min_width_nm',100),'minimum width',0,50000)
            gap=number(params.get('min_gap_nm',100),'minimum gap',0,50000)
            measured,overlay=mask_rules(mask,support,recipe.pitch_nm,width,gap)
            report['feature_screen']=measured
            planes={'local_feature_flags':overlay,'mask':mask}
        elif operation=='profile':
            support=valid
            planes={k:result[k] for k in ('aerial','latent','resist')}
            table=line_profile(planes,support,params.get('row',mask.shape[0]//2))
            report['row_px']=int(params.get('row',mask.shape[0]//2))
        elif operation=='window':
            y=int(number(params.get('row',mask.shape[0]//2),'row',0,mask.shape[0]-1))
            dose_low=number(params.get('dose_low',.6),'low dose',.1,4)
            dose_high=number(params.get('dose_high',1.5),'high dose',dose_low,4)
            focus_max=number(params.get('focus_max_nm',150),'focus range',0,2000)
            required=number(params.get('required_cd_nm',700),'required CD',0,50000)
            tolerance=number(params.get('cd_tolerance_nm',60),'CD tolerance',0,50000)
            pairs=parse_endpoint_pairs(params.get('endpoint_pairs'),mask.shape)
            win=focus_dose_window(mask,support,recipe,row=y,dose_low=dose_low,dose_high=dose_high,
                                  focus_max=focus_max,required_cd_nm=required,cd_tolerance_nm=tolerance,
                                  endpoint_pairs=pairs)
            rows=win['rows'];accepted=win['cd_grid']
            report.update(criterion='At least one fully bounded section within the stated CD tolerance',
                          warning='CD acceptance does not certify connectivity, isolation, or an entire circuit.',
                          accepted_samples=int(accepted.sum()),tested_samples=len(rows),
                          row_px=int(y),required_cd_nm=required,tolerance_nm=tolerance,
                          focus_values_nm=win['focus_values'],
                          dose_values=win['dose_values'])
            planes={'CD_acceptance_grid':accepted}
            units={'CD_acceptance_grid':'rows focus; columns dose; 1=CD accepted'}
            if pairs:
                report['endpoint_pairs']=pairs
                report['endpoint_convention']=('coordinates [x=column,y=row] from top-left; '
                                               '4-neighbour raster connection; diagonal contact is not connected')
                report['endpoint_cells_passed']=int(win['endpoint_grid'].sum())
                report['usable_samples']=int(win['usable_grid'].sum())
                report['usable_criterion']=('CD accepted at this section AND every endpoint pair verified '
                                             'by full-raster 4-connectivity at the same focus/dose')
                planes['endpoint_pass_grid']=win['endpoint_grid']
                planes['usable_grid']=win['usable_grid']
                units['endpoint_pass_grid']='rows focus; columns dose; 1=all endpoint relations met'
                units['usable_grid']='rows focus; columns dose; 1=CD+endpoint requirements both met'
            table=rows
            support=np.ones(accepted.shape,bool)
    return {'source_id':source_id,'comparison_id':comparison_id,'operation':operation,'params':params,
            'report':report,'table':table,'planes':planes,'support':support,'units':units}
