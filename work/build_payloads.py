import json, hashlib
from pathlib import Path

sids = json.load(open('/workspace/work/sids2.json'))
rep = json.load(open('/workspace/output/MD-01-adopted-mask-report.json'))
target_sha_file = hashlib.sha256(Path('/workspace/output/MD-01-target.png').read_bytes()).hexdigest()
mask_sha_file = hashlib.sha256(Path('/workspace/output/MD-01-adopted-mask.png').read_bytes()).hexdigest()

endpoint_pairs = [
    {'relation': 'connect', 'a': [24, 28], 'b': [92, 28]},
    {'relation': 'isolate', 'a': [30, 68], 'b': [74, 68]},
]
base_params = {
    'tone': 'clear',
    'sigma_px': 2.5, 'dose': 1.0, 'focus_nm': 0.0, 'focus_scale_nm': 150.0,
    'threshold': 0.5, 'diffusion_px': 0.0,
    'row': 68,
    'dose_low': 0.6, 'dose_high': 1.5, 'focus_max_nm': 150,
    'required_cd_nm': 700, 'cd_tolerance_nm': 60,
    'min_width_nm': 100, 'min_gap_nm': 100,
    'endpoint_pairs': endpoint_pairs,
    'endpoint_pairs_text': 'C 24,28-92,28; I 30,68-74,68',
    'adoption': {
        'task': 'MD-01 teaching exposure: fine top bridge must develop connected; narrow bottom slit must stay separated',
        'coordinate_convention': '[x=column,y=row], origin top-left; 4-neighbour connectivity; diagonal contact not connected',
        'target_source_id': sids['target'],
        'target_file_sha256': target_sha_file,
        'adopted_mask_source_id': sids['adopted'],
        'adopted_mask_file': '/workspace/output/MD-01-adopted-mask.png',
        'adopted_mask_sha256': mask_sha_file,
        'grid': [128, 96], 'pitch_nm': 20.0, 'strict_binary_states': [0, 1],
        'selected_edits_same_semantics_as_rectangle_api': [
            {'left': 42, 'top': 26, 'right': 76, 'bottom': 33, 'transmission': 1.0,
             'purpose': 'Reinforce the 3 px (60 nm) top bridge to a 7 px band so the Gaussian+threshold transfer keeps a continuous 4-neighbour chain at nominal with margin'},
            {'left': 51, 'top': 56, 'right': 58, 'bottom': 84, 'transmission': 0.0,
             'purpose': 'Widen the 3 px bottom slit to a 7 px opaque gap by removing two edge columns from each bottom block, so the blurred slit does not merge'},
        ],
        'selection_rationale': ('Chosen as the balanced Pareto point from the general correction-family search: '
            'smallest canonical two-rectangle design that passes both endpoint relations at nominal with margin, '
            'covers the entire adjacent 3x3 scan core (focus +-50 nm, dose 0.95/1.00/1.05) and the +-100 nm / '
            '0.85-1.15 near core (35/35), while keeping contour damage lower than the thicker max-window variants '
            '(auto balanced search reached 125/133 usable at XOR 416; adopted design reaches 121/133 at XOR 348).'),
        'nominal_result': rep['nominal'],
        'scan_summary': rep['scan_summary'],
        'artifacts': {
            'mask_png': '/workspace/output/MD-01-adopted-mask.png',
            'target_png': '/workspace/output/MD-01-target.png',
            'nominal_verification': '/workspace/output/MD-01-adopted-mask-nominal-verification.json',
            'contour_overlay_rgb_red_extra_green_agree_blue_missing': '/workspace/output/MD-01-adopted-mask-contour-overlay.png',
            'missing_pixels': '/workspace/output/MD-01-adopted-mask-missing.png',
            'extra_pixels': '/workspace/output/MD-01-adopted-mask-extra.png',
            'scan_csv_133_points': '/workspace/output/MD-01-adopted-mask-scan-7x19.csv',
            'scan_grid_png': '/workspace/output/MD-01-adopted-mask-usable-grid.png',
            'endpoint_map': '/workspace/output/MD-01-adopted-mask-endpoint-map.png',
            'full_report': '/workspace/output/MD-01-adopted-mask-report.json',
        },
        'reuse_for_new_targets': 'python3 scripts/solve_endpoint_mask.py --target <new.png> --connect x1,y1,x2,y2 --isolate x1,y1,x2,y2 [--edit ...] --outdir <dir>; or use the Generate corrected binary mask button in the MaskDose UI',
    },
}

contour_payload = {
    'title': 'MD-01 采用掩膜 · 名义参数轮廓与两对端点核对 (gsb-373)',
    'source_id': sids['adopted'],
    'comparison_id': sids['target'],
    'operation': 'contour',
    'params': base_params,
}
window_payload = {
    'title': 'MD-01 采用掩膜 · 现有7离焦x19剂量扫描 CD旁逐点核端点 (gsb-373)',
    'source_id': sids['adopted'],
    'comparison_id': sids['target'],
    'operation': 'window',
    'params': base_params,
}
json.dump(contour_payload, open('/workspace/work/payload_contour.json', 'w'), ensure_ascii=False)
json.dump(window_payload, open('/workspace/work/payload_window.json', 'w'), ensure_ascii=False)
print('payloads written; adopted', sids['adopted'], 'target', sids['target'])
print('scan summary:', json.dumps(rep['scan_summary'], ensure_ascii=False))
