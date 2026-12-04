#!/usr/bin/env python3
"""Endpoint-constrained binary mask synthesis for MaskDose.

General entry point for the task workflow (the workspace web app exposes the
same engine through /mask/api/synthesize and the Focus-exposure window with
endpoint_pairs). Example for the MD-01 teaching case:

    python scripts/solve_endpoint_mask.py \
        --target output/MD-01-target.png \
        --connect 24,28,92,28 --isolate 30,68,74,68 \
        --row 68 \
        --edit 42,26,76,33,1 --edit 51,56,58,84,0 \
        --outdir output --name MD-01-adopted-mask

Coordinates are (x=column, y=row), origin top-left, 20 nm/px. Without --edit the
tool runs the deterministic correction-family search and greedy fallback and
picks under --policy (balanced by default). With --edit the supplied strict
rectangle edits (same semantics as the workbench rectangle editor) are the
adopted mask, while the full candidate family is still searched and ranked so
the choice is evidence-backed rather than asserted.

The process scan always uses the existing seven focus levels and nineteen dose
levels; each of the 133 cells carries the original row-CD result plus the real
4-neighbour relation of every endpoint pair. A cell is usable only when CD and
all endpoint requirements pass together.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
from PIL import Image, ImageDraw

from maskdose.model import Recipe, png, parse_endpoint_text, parse_endpoint_pairs
from maskdose.synth import (SynthError, load_target_image, binary_target,
                            validate_endpoint_evidence, apply_rect_edits,
                            family_candidates, evaluate_candidate, rank_candidates,
                            write_mask_png, write_scan_csv, render_grid_png,
                            _json_safe, candidate_summary, auto_synthesize)


def parse_quad(text: str, relation: str):
    parts = [p.strip() for p in text.split(',')]
    if len(parts) != 4:
        raise argparse.ArgumentTypeError(f'expected x1,y1,x2,y2, got {text!r}')
    x1, y1, x2, y2 = (int(float(v)) for v in parts)
    return {'relation': relation, 'a': [x1, y1], 'b': [x2, y2]}


def parse_rect(text: str):
    parts = [p.strip() for p in text.split(',')]
    if len(parts) != 5:
        raise argparse.ArgumentTypeError('edit must be left,top,right,bottom,transmission')
    l, t, r, b = (int(float(v)) for v in parts[:4])
    v = float(parts[4])
    if not (0 <= l < r and 0 <= t < b):
        raise argparse.ArgumentTypeError('rectangle requires 0<=left<right and 0<=top<bottom')
    if not (0.0 <= v <= 1.0):
        raise argparse.ArgumentTypeError('transmission must be in [0,1]')
    return {'left': l, 'top': t, 'right': r, 'bottom': b, 'transmission': v}


def draw_endpoint_verification(mask, nominal, pairs, path, pitch=20.0, scale=5):
    """Native-grid verification picture: developed opening, target outline, endpoints."""
    resist = nominal['_resist']
    valid = nominal['_valid']
    r = (np.asarray(resist) > 0.5) & np.asarray(valid, bool)
    h, w = r.shape
    canvas = np.full((h, w, 3), 255, dtype=np.uint8)
    canvas[r] = (214, 236, 224)          # pale green developed opening
    # target outline in light blue
    t = np.zeros((h, w), bool)
    # target is passed via closure? reconstruct from nominal contour not available;
    # draw developed raster only plus markers.
    img = Image.fromarray(canvas).resize((w * scale, h * scale), Image.NEAREST)
    d = ImageDraw.Draw(img)
    colors = {'connect': (20, 120, 60), 'isolate': (180, 40, 40)}
    for c in nominal['endpoint_checks']:
        col = colors[c['relation']]
        for role in ('a_xy', 'b_xy'):
            x, y = c[role]
            X, Y = x * scale, y * scale
            d.ellipse([X - 5, Y - 5, X + 5, Y + 5], outline=col, width=3)
            d.text((X + 6, Y - 6), f"{c['relation'][0].upper()}{role[0].upper()}", fill=col)
    # label relation result at midpoint
    for c in nominal['endpoint_checks']:
        (x1, y1), (x2, y2) = c['a_xy'], c['b_xy']
        mx, my = ((x1 + x2) // 2) * scale, ((y1 + y2) // 2) * scale
        tag = 'OK' if c['requirement_met'] else 'FAIL'
        d.rectangle([mx - 14, my - 10, mx + 14, my + 6], fill=(255, 255, 255))
        d.text((mx - 12, my - 9), tag, fill=colors[c['relation']])
    img.save(path, format='PNG')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--target', help='selected target opening image (PNG/JPEG/TIFF on the native grid)')
    ap.add_argument('--teaching-md01', action='store_true',
                    help='use the canonical procedural MD-01 target array instead of a file')
    ap.add_argument('--connect', action='append', default=[],
                    type=lambda text: parse_quad(text, 'connect'), metavar='x1,y1,x2,y2',
                    help='endpoint pair that must be connected (repeatable)')
    ap.add_argument('--isolate', action='append', default=[],
                    type=lambda text: parse_quad(text, 'isolate'), metavar='x1,y1,x2,y2',
                    help='endpoint pair that must stay separated (repeatable)')
    ap.add_argument('--endpoints-text', default='',
                    help='compact syntax, e.g. "C 24,28-92,28; I 30,68-74,68"')
    ap.add_argument('--edit', action='append', default=[], type=parse_rect,
                    help='strict rectangle edit left,top,right,bottom,transmission (repeatable; '
                         'right/bottom excluded; transmission 1 clears, 0 makes opaque)')
    ap.add_argument('--policy', default='balanced', choices=['balanced', 'min-contour', 'max-window'])
    ap.add_argument('--outdir', default='mask-solve-out')
    ap.add_argument('--name', default='adopted-mask')
    # Initial recipe (defaults are the MaskDose initial parameters).
    ap.add_argument('--pitch', type=float, default=20.0)
    ap.add_argument('--sigma', type=float, default=2.5)
    ap.add_argument('--dose', type=float, default=1.0)
    ap.add_argument('--focus', type=float, default=0.0)
    ap.add_argument('--focus-scale', type=float, default=150.0)
    ap.add_argument('--threshold', type=float, default=0.5)
    ap.add_argument('--diffusion', type=float, default=0.0)
    # Existing scan settings (workbench window defaults; row default is the UI row 68).
    ap.add_argument('--row', type=int, default=68)
    ap.add_argument('--required-cd', type=float, default=700.0)
    ap.add_argument('--cd-tol', type=float, default=60.0)
    ap.add_argument('--dose-low', type=float, default=0.6)
    ap.add_argument('--dose-high', type=float, default=1.5)
    ap.add_argument('--focus-max', type=float, default=150.0)
    ap.add_argument('--skip-family-search', action='store_true')
    args = ap.parse_args(argv)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # ---- Load selected target (the source of truth for endpoint evidence) ----
    target_sha = None
    if args.teaching_md01:
        t = np.zeros((96, 128), bool)
        t[16:44, 12:42] = 1; t[28:31, 42:76] = 1; t[16:44, 76:108] = 1
        t[56:84, 18:53] = 1; t[56:84, 56:95] = 1
        gray = t.astype(float)
        support = np.ones_like(t)
        target_sha = 'canonical-MD-01-array'
    elif args.target:
        gray, support = load_target_image(args.target)
        target_sha = hashlib.sha256(Path(args.target).read_bytes()).hexdigest()
    else:
        raise SystemExit('Provide --target PATH or --teaching-md01')
    target = binary_target(gray)
    h, w = target.shape

    pairs = list(args.connect) + list(args.isolate)
    if args.endpoints_text:
        pairs += parse_endpoint_text(args.endpoints_text, target.shape)
    pairs = parse_endpoint_pairs(pairs, target.shape)
    if not pairs:
        raise SystemExit('At least one --connect/--isolate pair or --endpoints-text is required')
    validate_endpoint_evidence(target, support, pairs)

    recipe = Recipe.read({'pitch_nm': args.pitch, 'sigma_px': args.sigma,
                           'dose': args.dose, 'focus_nm': args.focus,
                           'focus_scale_nm': args.focus_scale, 'threshold': args.threshold,
                           'diffusion_px': args.diffusion, 'tone': 'clear'})
    scan_kwargs = dict(row=args.row, required_cd_nm=args.required_cd,
                       cd_tolerance_nm=args.cd_tol, dose_low=args.dose_low,
                       dose_high=args.dose_high, focus_max_nm=args.focus_max)

    # ---- Adopted mask: explicit edits (deterministic adoption) or auto search ----
    family_report = []
    if args.edit:
        adopted = apply_rect_edits(target, args.edit)
        chosen_name = 'explicit-adopted-rect-edits'
        chosen_cand = type('C', (), {'name': chosen_name, 'mask': adopted, 'kind': 'explicit-edits',
                                     'knobs': {'edits': args.edit}, 'note': ''})()
        chosen_eval = evaluate_candidate(chosen_cand, target, support, recipe, pairs,
                                         args.pitch, scan_kwargs)
        if not args.skip_family_search:
            cands = family_candidates(target, pairs)
            evals = [evaluate_candidate(c, target, support, recipe, pairs, args.pitch, scan_kwargs)
                     for c in cands]
            evals.append(chosen_eval)
            ranked = rank_candidates(evals, args.policy)
            family_report = [candidate_summary(e) for e in ranked]
    else:
        result = auto_synthesize(gray, support, pairs, recipe, pitch_nm=args.pitch,
                                 row=args.row, required_cd_nm=args.required_cd,
                                 cd_tolerance_nm=args.cd_tol, policy=args.policy)
        adopted = result['mask']
        # Re-evaluate chosen with full artifact access.
        chosen_cand = type('C', (), {'name': result['report']['chosen']['name'], 'mask': adopted,
                                     'kind': 'auto', 'knobs': {}, 'note': ''})()
        chosen_eval = evaluate_candidate(chosen_cand, target, support, recipe, pairs,
                                         args.pitch, scan_kwargs)
        family_report = result['report']['ranking']
        ranked_names = result['ranked']
    if set(np.unique(adopted)).issubset({0, 1}) is False:
        raise SynthError('Adopted mask is not strictly binary')

    nom = chosen_eval['nominal']
    scan = chosen_eval['scan']
    win = scan['window']
    summary = scan['summary']

    # ---- Write deliverables ----
    mask_path = write_mask_png(adopted, outdir / f'{args.name}.png')
    write_scan_csv(scan['rows'], outdir / f'{args.name}-scan-7x19.csv')
    (outdir / f'{args.name}-scan-report.json').write_text(json.dumps(_json_safe(
        {'summary': summary, 'rows': scan['rows']}), ensure_ascii=False, indent=2), encoding='utf-8')
    (outdir / f'{args.name}-nominal-verification.json').write_text(json.dumps(_json_safe(
        {'target_sha256': target_sha, 'recipe': recipe.json(), 'pairs': pairs,
         'endpoint_checks': nom['endpoint_checks'], 'contour': nom['contour'],
         'endpoint_all_met': nom['endpoint_all_met'],
         'edited_pixels_vs_target': nom['edited_pixels_vs_target']}),
        ensure_ascii=False, indent=2), encoding='utf-8')
    overlay_path = outdir / f'{args.name}-contour-overlay.png'
    overlay_path.write_bytes(png(nom['_overlay']))
    resist = nom['_resist'] > 0.5
    missing = (target & ~resist).astype(np.uint8)
    extra = (resist & ~target).astype(np.uint8)
    (outdir / f'{args.name}-missing.png').write_bytes(png(missing.astype(float)))
    (outdir / f'{args.name}-extra.png').write_bytes(png(extra.astype(float)))
    grid_path = render_grid_png(win, outdir / f'{args.name}-usable-grid.png',
                                title=f'{args.name}: green=CD+endpoints usable')
    vmap_path = outdir / f'{args.name}-endpoint-map.png'
    draw_endpoint_verification(adopted, nom, pairs, vmap_path, args.pitch)
    report = {'format': 'maskdose-adoption-v1', 'target_sha256': target_sha,
              'args': {k: v for k, v in vars(args).items() if k not in ('connect', 'isolate')},
              'pairs': pairs, 'recipe': recipe.json(), 'scan_settings': scan_kwargs,
              'adopted_mask_png': str(mask_path),
              'nominal': {'endpoint_all_met': nom['endpoint_all_met'],
                          'endpoint_checks': nom['endpoint_checks'],
                          'contour': nom['contour']},
              'scan_summary': summary,
              'family_ranking': family_report}
    (outdir / f'{args.name}-report.json').write_text(json.dumps(_json_safe(report),
                                                                ensure_ascii=False, indent=2),
                                                     encoding='utf-8')

    # ---- Console verdict ----
    print(f'Adopted binary mask : {mask_path}  ({adopted.shape[1]}x{adopted.shape[0]}, '
          f'unique={np.unique(adopted).tolist()}, clear={int(adopted.sum())})')
    for c in nom['endpoint_checks']:
        print(f"  {c['relation']:8s} ({c['a_xy'][0]},{c['a_xy'][1]})-({c['b_xy'][0]},{c['b_xy'][1]}) "
              f"open={c['a_open']}/{c['b_open']} same_label={c['same_component']} "
              f"labels={c['a_label']}/{c['b_label']} -> {'PASS' if c['requirement_met'] else 'FAIL'}")
    cc = nom['contour']
    print(f"  nominal contour vs target: XOR={cc['xor_pixels']} missing={cc['missing_target_pixels']} "
          f"extra={cc['extra_pixels']} IoU={cc['intersection_over_union']:.4f} "
          f"maxEdge actual->target={cc['actual_edge_to_target_max_nm']} nm "
          f"target->actual={cc['target_edge_to_actual_max_nm']} nm")
    print(f"  7x19 scan: CD {summary['cd_accepted']}/133, endpoints {summary['endpoint_cells_passed']}/133, "
          f"USABLE(CD+endpoints) {summary['usable_samples']}/133; "
          f"adjacent core9 usable {summary['core9_usable']}/9; near35 {summary['near35_usable']}/35")
    missing_path = outdir / f'{args.name}-missing.png'
    extra_path = outdir / f'{args.name}-extra.png'
    print(f'  artifacts: {overlay_path.name}, {missing_path.name}, {extra_path.name}, '
          f'{grid_path.name}, {vmap_path.name}, {(outdir / (args.name + "-scan-7x19.csv")).name}, '
          f'{(outdir / (args.name + "-report.json")).name}')
    if not nom['endpoint_all_met']:
        print('ERROR: adopted mask does not satisfy the nominal endpoint requirements', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
