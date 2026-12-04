from pathlib import Path
from io import BytesIO, StringIO
import json
import csv
import zipfile
import hashlib
import os
import numpy as np
from PIL import Image, ImageDraw
from flask import request, jsonify, render_template, send_file
from .model import Invalid, Recipe, decode, png, number, parse_endpoint_pairs
from .storage import Library, digest
from .engine import calculate, OPERATIONS
from .synth import auto_synthesize, SynthError

def public(result):
    out={k:v for k,v in result.items() if k not in ('planes','support')}
    out['layers']=[{'id':k,'shape':list(v.shape),'units':result['units'].get(k,'relative')} for k,v in result['planes'].items()]
    return out

def register(app, root):
    library=Library(root)
    app.extensions['maskdose']=library
    app.config['MAX_CONTENT_LENGTH']=96*1024*1024

    def run(data):
        if not isinstance(data,dict):
            raise Invalid('Expected a JSON object')
        return calculate(library,data.get('source_id'),data.get('operation'),data.get('params') or {},data.get('comparison_id'))

    def attachment(raw,name,mime):
        return send_file(BytesIO(raw),mimetype=mime,as_attachment=True,download_name=name)

    @app.errorhandler(Invalid)
    def invalid(error):
        return jsonify(error=str(error)),400

    @app.get('/')
    def home():
        return render_template('maskdose.html')

    @app.get('/health')
    def health():
        return jsonify(status='ready',product='MaskDose',model='educational-psf-threshold-v1')

    @app.get('/mask/api/state')
    def state():
        return jsonify(sources=library.sources(),findings=library.findings(),operations={k:v[0] for k,v in OPERATIONS.items()})

    @app.post('/mask/api/import')
    def import_source():
        upload=request.files.get('image')
        if not upload:
            raise Invalid('Choose an original image')
        raw=upload.read(12*1024*1024+1)
        image,support=decode(raw)
        pitch=number(request.form.get('pitch_nm',20),'pitch',.1,10000)
        origin=request.form.get('origin','User imported original; no provenance claim supplied')
        source=library.add(request.form.get('name') or upload.filename,request.form.get('role','mask'),raw,image.shape,pitch,origin)
        return jsonify(source=source)

    @app.post('/mask/api/teaching')
    def teaching():
        existing=[s for s in library.sources() if s['origin'].startswith('Procedural teaching original MD-01')]
        if existing:
            return jsonify(sources=existing,created=False)
        target=np.zeros((96,128),bool)
        target[16:44,12:42]=1;target[28:31,42:76]=1;target[16:44,76:108]=1
        target[56:84,18:53]=1;target[56:84,56:95]=1
        nominal=target.astype(float)
        sources=[]
        # The micrograph is a separately manufactured teaching image. It has its
        # own original bytes and declared bias; it is never labelled an SEM acquisition.
        from scipy.ndimage import gaussian_filter
        micro=(gaussian_filter(nominal,2.7)*.98>=.5).astype(float)
        yy,xx=np.indices(target.shape)
        spot=np.exp(-((xx-64)**2+(yy-48)**2)/(2*2.5**2))
        for name,role,array,note in [
            ('MD-01 · nominal binary mask','mask',nominal,'drawn binary mask'),
            ('MD-01 · desired opening layout','target',nominal,'intended opening artwork'),
            ('MD-01 · independent developed teaching image','micrograph',micro,'separate PSF=2.7px dose=.98 simulated return'),
            ('MD-01 · isolated optical spot','psf',spot,'sampled Gaussian spot sigma=2.5px')]:
            sources.append(library.add(name,role,png(array),array.shape,20,
                'Procedural teaching original MD-01; '+note+'; not a physical instrument capture'))
        return jsonify(sources=sources,created=True)

    @app.get('/mask/api/source/<sid>/image')
    def source_image(sid):
        raw=library.bytes(sid)
        array,support=decode(raw)
        return send_file(BytesIO(png(array,support)),mimetype='image/png')

    @app.get('/mask/api/source/<sid>/original')
    def original(sid):
        return attachment(library.bytes(sid),'original-'+sid+'.bin','application/octet-stream')

    @app.get('/mask/api/source/<sid>/mask-download')
    def mask_download(sid):
        """Download a mask source with its real image extension (the adopted binary mask)."""
        source=library.source(sid)
        raw=library.bytes(sid)
        is_png=raw[:8]==b'\x89PNG\r\n\x1a\n'
        safe=''.join(ch if ch.isalnum() or ch in '.-_' else '_' for ch in str(source['name']))[:80] or sid
        name=(safe+('.png' if is_png else '.bin'))
        return attachment(raw,name,'image/png' if is_png else 'application/octet-stream')

    @app.get('/mask/api/source/<sid>/probe')
    def probe(sid):
        a,s=decode(library.bytes(sid))
        x=int(number(request.args.get('x'),'x',0,a.shape[1]-1))
        y=int(number(request.args.get('y'),'y',0,a.shape[0]-1))
        source=library.source(sid)
        return jsonify(x_px=x,y_px=y,x_nm=x*source['pitch'],y_nm=y*source['pitch'],supported=bool(s[y,x]),transmission=float(a[y,x]) if s[y,x] else None,sha256=source['sha'])

    @app.post('/mask/api/source/<sid>/rectangle')
    def rectangle(sid):
        data=request.get_json()
        a,s=decode(library.bytes(sid))
        x0=int(number(data.get('left'),'left',0,a.shape[1]-1))
        x1=int(number(data.get('right'),'right',x0+1,a.shape[1]))
        y0=int(number(data.get('top'),'top',0,a.shape[0]-1))
        y1=int(number(data.get('bottom'),'bottom',y0+1,a.shape[0]))
        value=number(data.get('transmission',1),'transmission',0,1)
        a[y0:y1,x0:x1]=value
        source=library.source(sid)
        new=library.add(data.get('name','Edited mask'),'mask',png(a,s),a.shape,source['pitch'],
              f'User-edited rectangle from exact original {source["sha"]}; [{x0},{y0},{x1},{y1}], transmission {value}')
        return jsonify(source=new)

    @app.post('/mask/api/synthesize')
    def synthesize_endpoint_mask():
        """Generate a strict binary mask from the selected target + endpoint constraints.

        Uses the same forward model and the current recipe; the returned source is
        a new mask original with provenance linking the target digest and the
        constraints. The client then runs contour/window/save through the normal
        endpoints, so the adopted mask enters the existing scan and save/reopen flow.
        """
        data=request.get_json()
        target_id=data.get('comparison_id') or data.get('source_id')
        if not target_id:
            raise Invalid('Select the target opening original and endpoint pairs')
        target_source=library.source(target_id)
        gray,support=decode(library.bytes(target_id))
        params=data.get('params') or {}
        recipe=Recipe.read({'pitch_nm':target_source['pitch'],**params})
        pairs=parse_endpoint_pairs(params.get('endpoint_pairs'),gray.shape)
        if not pairs:
            raise Invalid('Enter at least one endpoint pair, e.g. C 24,28-92,28; I 30,68-74,68')
        try:
            result=auto_synthesize(gray,support,pairs,recipe,pitch_nm=recipe.pitch_nm,
                row=int(number(params.get('row',gray.shape[0]//2),'row',0,gray.shape[0]-1)),
                required_cd_nm=number(params.get('required_cd_nm',700),'required CD',0,50000),
                cd_tolerance_nm=number(params.get('cd_tolerance_nm',60),'CD tolerance',0,50000),
                policy=str(data.get('policy','balanced')))
        except SynthError as exc:
            raise Invalid(str(exc)) from exc
        mask=result['mask']
        chosen=result['report']['chosen']
        origin=('MaskDose endpoint synthesis v1 from target '
                f'{target_source["name"]} sha256={target_source["sha"]}; '
                f'pairs={json.dumps(pairs,ensure_ascii=False)}; policy={result["report"]["policy"]}; '
                f'chosen={chosen["name"]}; nominal_pass={chosen["nominal_endpoint_all_met"]}; '
                f'usable={chosen["scan"]["usable_samples"]}/133; strict binary same grid')[:600]
        source=library.add(data.get('name') or f'Endpoint-corrected mask · {chosen["name"]}',
                           'mask',png(mask.astype(float)),mask.shape,recipe.pitch_nm,origin)
        return jsonify(source=source,report=result['report'])

    @app.post('/mask/api/run')
    def perform():
        result=run(request.get_json())
        return jsonify(public(result))

    @app.post('/mask/api/preview')
    def preview():
        data=request.get_json()
        result=run(data)
        layer=data.get('layer') or next(iter(result['planes']))
        if layer not in result['planes']:
            raise Invalid('This layer is not in the operation')
        array=result['planes'][layer]
        if array.ndim==2:
            if layer=='component_labels':
                labels=array.astype(int)
                colors=np.array([[0,0,0],[.2,.8,.7],[.9,.5,.15],[.5,.4,.95],[.9,.3,.5],[.6,.8,.15]])
                image=png(colors[labels%len(colors)])
            elif layer=='edge_signed_distance_nm':
                scale=max(1,float(np.max(np.abs(array))))
                colored=np.dstack([np.maximum(array,0)/scale,np.zeros_like(array),np.maximum(-array,0)/scale])
                image=png(colored)
            else:
                image=png(array,result['support'])
        else:
            image=png(array)
        return send_file(BytesIO(image),mimetype='image/png')

    @app.post('/mask/api/save')
    def save():
        data=request.get_json()
        result=run(data)
        document=public(result)
        document['result_digest']=digest(json.dumps(document,sort_keys=True,allow_nan=False).encode())
        return jsonify(finding=library.save(data.get('title'),document))

    @app.get('/mask/api/finding/<fid>')
    def finding(fid):
        return jsonify(finding=library.finding(fid))

    @app.post('/mask/api/finding/<fid>/reproduce')
    def reproduce(fid):
        finding=library.finding(fid)
        document=finding['document']
        for sid,sha in document['originals'].items():
            if digest(library.bytes(sid))!=sha:
                raise Invalid('Saved original has changed')
        actual=public(run(document))
        calculated=digest(json.dumps(actual,sort_keys=True,allow_nan=False).encode())
        return jsonify(matches=calculated==document['result_digest'],actual=actual,saved_digest=document['result_digest'],actual_digest=calculated)

    def csv_bytes(result):
        lines=result['table']
        if not lines:
            lines=[{'key':key,'value':json.dumps(value,ensure_ascii=False)} for key,value in result['report'].items()]
        fields=list(dict.fromkeys(key for row in lines for key in row))
        out=StringIO()
        writer=csv.DictWriter(out,fieldnames=fields)
        writer.writeheader();writer.writerows(lines)
        return out.getvalue().encode('utf-8-sig')

    @app.get('/mask/api/finding/<fid>/csv')
    def export_csv(fid):
        result=run(library.finding(fid)['document'])
        return attachment(csv_bytes(result),'maskdose-'+fid+'.csv','text/csv')

    @app.get('/mask/api/finding/<fid>/image')
    def export_image(fid):
        result=run(library.finding(fid)['document'])
        layer=request.args.get('layer') or next(iter(result['planes']))
        if layer not in result['planes']:
            raise Invalid('Layer not found')
        a=result['planes'][layer]
        if a.ndim==2 and layer in result['units']:
            raise Invalid('Use numeric archive to preserve physical values for this layer')
        return attachment(png(a,result['support'] if a.ndim==2 else None),'maskdose-'+layer+'.png','image/png')

    @app.get('/mask/api/finding/<fid>/packet')
    def export_packet(fid):
        finding=library.finding(fid)
        result=run(finding['document'])
        document=finding['document']
        meta={'format':'maskdose-evidence-v1','finding':finding,'sources':[library.source(s) for s in document['originals']]}
        b=BytesIO()
        with zipfile.ZipFile(b,'w',zipfile.ZIP_DEFLATED) as archive:
            archive.writestr('receipt.json',json.dumps(meta,ensure_ascii=False,indent=2))
            for sid in document['originals']:
                archive.writestr('originals/'+sid,library.bytes(sid))
            archive.writestr('measurements.csv',csv_bytes(result))
            for key,a in result['planes'].items():
                temp=BytesIO();np.save(temp,a,allow_pickle=False)
                archive.writestr('numeric/'+key+'.npy',temp.getvalue())
            temp=BytesIO();np.save(temp,result['support'],allow_pickle=False)
            archive.writestr('numeric/support.npy',temp.getvalue())
        return attachment(b.getvalue(),'maskdose-'+fid+'.zip','application/zip')

    @app.post('/mask/api/exchange')
    def exchange():
        upload=request.files.get('packet')
        if not upload:
            raise Invalid('Select an evidence ZIP')
        raw=upload.read(32*1024*1024+1)
        if len(raw)>32*1024*1024:
            raise Invalid('Evidence package exceeds 32 MiB')
        try:
            archive=zipfile.ZipFile(BytesIO(raw))
            members=archive.infolist()
            if len(members)>40 or sum(x.file_size for x in members)>48*1024*1024:
                raise Invalid('Evidence package exceeds expansion budget')
            names=archive.namelist()
            if len(names)!=len(set(names)):
                raise Invalid('Duplicate package member')
            meta=json.loads(archive.read('receipt.json'))
            if meta.get('format')!='maskdose-evidence-v1':
                raise Invalid('Unknown evidence format')
            originals={s['id']:(s,archive.read('originals/'+s['id'])) for s in meta['sources']}
            for old,(source,content) in originals.items():
                if digest(content)!=source['sha']:
                    raise Invalid('An original digest does not match')
                decode(content)
            if request.form.get('action')!='restore':
                return jsonify(valid=True,source_count=len(originals),title=meta['finding']['title'])
            replacements={}
            for old,(source,content) in originals.items():
                a,s=decode(content)
                new=library.add(source['name'],source['role'],content,a.shape,number(source['pitch'],'pitch',.1,10000),source['origin'])
                replacements[old]=new['id']
            doc=meta['finding']['document']
            doc['source_id']=replacements[doc['source_id']]
            if doc.get('comparison_id'):
                doc['comparison_id']=replacements[doc['comparison_id']]
            actual=public(run(doc))
            actual['result_digest']=digest(json.dumps(actual,sort_keys=True,allow_nan=False).encode())
            saved=library.save(meta['finding']['title']+' (restored)',actual)
            return jsonify(valid=True,finding=saved)
        except (zipfile.BadZipFile,KeyError,TypeError,ValueError) as exc:
            raise Invalid('Invalid evidence package: '+str(exc)) from exc

if __name__=='__main__':
    from image_lab import create_app
    root=Path(os.environ.get('MASKDOSE_DATA','runtime-data'))
    app=create_app(root/'preparation')
    register(app,root/'library')
    app.run(host=os.environ.get('MASKDOSE_HOST','127.0.0.1'),port=int(os.environ.get('PORT',20773)),threaded=False)
