"""General binary mask synthesis for MaskDose endpoint-constrained exposures.

Given a selected target opening layout and explicit endpoint constraints, this
module searches strictly binary (fully clear / fully opaque) masks on the same
native grid and selects one using the *real* MaskDose forward model
(:mod:`maskdose.model` + :func:`maskdose.engine.focus_dose_window`).

Hard evidence rules
-------------------
* Every endpoint must be a supported pixel of the selected target opening
  (``target[x, y] >= 0.5`` and alpha support). Coordinates are ``(x=column,
  y=row)`` with the origin at the top-left, exactly like the workbench probe.
* A connect constraint passes only when, after a genuine recalculation at the
  stated recipe, both endpoints are cleared and share one 4-neighbour component
  of the developed raster. Diagonal contact is never a connection.
* An isolate constraint passes only when both endpoints are cleared and belong
  to different 4-neighbour components.
* Process robustness is read point by point on the existing seven-focus /
  nineteen-dose grid together with the section CD criterion; nominal point or
  component counts are never used to infer a process window.

The module is deliberately model-faithful: it adds no second optical model.
"""
from __future__ import annotations

import json
from collections import deque
from dataclasses import dataclass, asdict, field
from pathlib import Path

import numpy as np
from scipy.ndimage import label, binary_dilation, distance_transform_edt

from .model import (Recipe, Invalid, decode, png, expose, contour_compare,
                    parse_endpoint_pairs, endpoint_relations)
from .engine import focus_dose_window

SQUARE3 = np.ones((3, 3), dtype=bool)


class SynthError(ValueError):
    """The target/endpoints cannot support a truthful synthesis."""


@dataclass
class RectEdit:
    """Same semantics as POST /mask/api/source/<id>/rectangle (right/bottom excluded)."""
    left: int
    top: int
    right: int
    bottom: int
    transmission: float = 1.0

    def apply(self, canvas: np.ndarray) -> None:
        canvas[int(self.top):int(self.bottom), int(self.left):int(self.right)] = float(self.transmission)

    def to_dict(self) -> dict:
        return asdict(self)


def load_target_image(path) -> tuple[np.ndarray, np.ndarray]:
    """Decode a target image file with the workbench decoder (same limits/rules)."""
    raw = Path(path).read_bytes()
    gray, support = decode(raw)
    return gray, support


def binary_target(gray: np.ndarray) -> np.ndarray:
    return (np.asarray(gray, dtype=float) >= 0.5).astype(bool)


def validate_endpoint_evidence(target: np.ndarray, support, pairs) -> None:
    """Reject specs whose endpoints are not inside original-supported openings."""
    h, w = target.shape
    for p in pairs:
        for role, (x, y) in (('a', p['a']), ('b', p['b'])):
            x, y = int(x), int(y)
            if not (0 <= x < w and 0 <= y < h):
                raise SynthError(f'Endpoint {role}=({x},{y}) is outside the {w}x{h} grid')
            if support is not None and not bool(np.asarray(support)[y, x]):
                raise SynthError(f'Endpoint ({x},{y}) has no original image support; '
                                 'missing evidence cannot count as success')
            if not bool(target[y, x]):
                raise SynthError(
                    f'Endpoint ({x},{y}) is not inside the selected target opening '
                    f'(target[{y},{x}]={float(target[y, x]):.0f}). Endpoints must lie in '
                    'openings supported by the original target; refusing to fabricate a link.')


def apply_rect_edits(target_binary: np.ndarray, edits) -> np.ndarray:
    """Apply ordered rectangle edits and return a strict 0/1 mask."""
    canvas = target_binary.astype(float).copy()
    for edit in edits or []:
        e = RectEdit(**edit) if isinstance(edit, dict) else edit
        e.apply(canvas)
    return (canvas >= 0.5).astype(np.uint8)


def bfs_path(passable: np.ndarray, start, goal):
    """Shortest 4-neighbour path as a list of (x, y), or None."""
    h, w = passable.shape
    sx, sy = int(start[0]), int(start[1])
    gx, gy = int(goal[0]), int(goal[1])
    if not (0 <= sx < w and 0 <= sy < h and 0 <= gx < w and 0 <= gy < h):
        return None
    if not bool(passable[sy, sx]) or not bool(passable[gy, gx]):
        return None
    prev = {(sx, sy): None}
    queue = deque([(sx, sy)])
    while queue:
        x, y = queue.popleft()
        if (x, y) == (gx, gy):
            break
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nx, ny = x + dx, y + dy
            if 0 <= nx < w and 0 <= ny < h and bool(passable[ny, nx]) and (nx, ny) not in prev:
                prev[(nx, ny)] = (x, y)
                queue.append((nx, ny))
    if (gx, gy) not in prev:
        return None
    path = []
    cur = (gx, gy)
    while cur is not None:
        path.append(cur)
        cur = prev[cur]
    return path[::-1]


def _path_mask(shape, path) -> np.ndarray:
    m = np.zeros(shape, dtype=bool)
    if path:
        for x, y in path:
            m[y, x] = True
    return m


def connect_corridor_zone(target: np.ndarray, pair, radius: int) -> np.ndarray:
    """Pixels added to the mask to reinforce a connect corridor.

    Follows the shortest target-opening path between the endpoints (the intended
    link in the selected artwork); if the target has no such path it falls back
    to the shortest grid path, i.e. it designs a new link explicitly.
    """
    path = bfs_path(target, pair['a'], pair['b'])
    if path is None:
        path = bfs_path(np.ones_like(target, dtype=bool), pair['a'], pair['b'])
    zone = _path_mask(target.shape, path)
    if radius > 0 and zone.any():
        zone = binary_dilation(zone, structure=SQUARE3, iterations=int(radius))
    return zone


def isolate_barrier_zone(target: np.ndarray, pair, carve: int) -> np.ndarray:
    """Opaque barrier zone that widens the narrow neck between isolate endpoints.

    When the endpoints sit in two distinct target components (the designed
    narrow slit), the zone is the dilation of the two facing boundary lines;
    otherwise a generic trench across the shortest grid path is used.
    """
    labels, n = label(target)
    ax, ay = pair['a']
    bx, by = pair['b']
    ca, cb = int(labels[ay, ax]), int(labels[by, bx])
    if ca != 0 and cb != 0 and ca != cb:
        dist_to_cb = distance_transform_edt(labels != cb)
        dist_to_ca = distance_transform_edt(labels != ca)
        gap = float(dist_to_ca[labels == cb].min())
        face_a = (labels == ca) & (dist_to_cb <= gap + 1e-9)
        face_b = (labels == cb) & (dist_to_ca <= gap + 1e-9)
        zone = face_a | face_b
        if carve > 0:
            zone = binary_dilation(zone, structure=SQUARE3, iterations=int(carve))
        return zone
    # Generic case: carve a wider trench around the middle of the shortest path.
    path = bfs_path(np.ones_like(target, dtype=bool), pair['a'], pair['b']) or []
    mid = path[max(0, len(path) // 2 - max(1, len(path) // 6)):
                    min(len(path), len(path) // 2 + max(1, len(path) // 6) + 1)]
    zone = _path_mask(target.shape, mid)
    radius = int(carve) + 2
    if zone.any():
        zone = binary_dilation(zone, structure=SQUARE3, iterations=radius)
    return zone


@dataclass
class Candidate:
    name: str
    mask: np.ndarray
    kind: str
    knobs: dict = field(default_factory=dict)
    note: str = ''


def family_candidates(target: np.ndarray, pairs, *, bridge_radii=range(0, 7),
                      gap_carves=range(0, 4)) -> list[Candidate]:
    """Build the deterministic correction family for the given constraints.

    Each connect pair contributes a corridor thickening radius (0 = leave the
    target link untouched); each isolate pair contributes a neck-widening carve
    radius (0 = remove only the facing edge columns). Cartesian combinations are
    evaluated; the family is small because corrections are local to the corridors.
    """
    connect_idx = [i for i, p in enumerate(pairs) if p['relation'] == 'connect']
    isolate_idx = [i for i, p in enumerate(pairs) if p['relation'] == 'isolate']
    cr = list(bridge_radii)
    ge = list(gap_carves)

    def build(connect_knobs: dict, isolate_knobs: dict, name: str, kind: str):
        m = target.astype(np.uint8).copy()
        desc = {}
        for i in connect_idx:
            r = int(connect_knobs[i])
            if r > 0:
                zone = connect_corridor_zone(target, pairs[i], r)
                m[zone] = 1
                desc[f'connect{i}_radius'] = r
        for i in isolate_idx:
            e = int(isolate_knobs[i])
            zone = isolate_barrier_zone(target, pairs[i], e)
            m[zone] = 0
            desc[f'isolate{i}_carve'] = e
        return Candidate(name=name, mask=(m >= 0.5).astype(np.uint8), kind=kind, knobs=desc)

    candidates = [Candidate(name='baseline-target', mask=target.astype(np.uint8).copy(),
                           kind='baseline', knobs={})]
    # One-dimensional sweeps first (keeps the search explainable and bounded).
    for i in connect_idx:
        for r in cr:
            if r == 0:
                continue
            ck = {j: 0 for j in connect_idx}; ck[i] = r
            ik = {j: 0 for j in isolate_idx}
            candidates.append(build(ck, ik, f'connect{i}-bridge-r{r}', 'bridge-thicken'))
    for i in isolate_idx:
        for e in ge:
            if e == 0:
                # e=0 is still a real edit (facing edge columns removed).
                ck = {j: 0 for j in connect_idx}
                ik = {j: 0 for j in isolate_idx}; ik[i] = 0
                candidates.append(build(ck, ik, f'isolate{i}-gap-carve0', 'gap-widen'))
            else:
                ck = {j: 0 for j in connect_idx}
                ik = {j: 0 for j in isolate_idx}; ik[i] = e
                candidates.append(build(ck, ik, f'isolate{i}-gap-carve{e}', 'gap-widen'))
    # Combined sweeps for the common one-connect + one-isolate case.
    if len(connect_idx) == 1 and len(isolate_idx) == 1:
        ci, ii = connect_idx[0], isolate_idx[0]
        for r in cr:
            for e in ge:
                ck = {ci: r}; ik = {ii: e}
                name = f'combo-bridge-r{r}-gap-e{e}'
                candidates.append(build(ck, ik, name, 'combined'))
    # De-duplicate by mask bytes.
    seen = set()
    unique = []
    for c in candidates:
        key = c.mask.tobytes()
        if key in seen:
            continue
        seen.add(key)
        unique.append(c)
    return unique


def nominal_evaluation(mask: np.ndarray, target: np.ndarray, target_support,
                      recipe: Recipe, pairs, pitch_nm: float) -> dict:
    """Full nominal recalculation: endpoint truth plus target contour report."""
    mask_f = mask.astype(float)
    mask_support = np.ones(mask.shape, dtype=bool)
    result = expose(mask_f, mask_support, recipe)
    resist = result['resist']
    valid = result['support']
    checks, labels = endpoint_relations(resist, valid, pairs)
    comp_support = valid if target_support is None else (valid & np.asarray(target_support, bool))
    contour, overlay, signed = contour_compare(resist, target >= 0.5, comp_support, pitch_nm)
    endpoint_ok = all(c['requirement_met'] for c in checks)
    edited_pixels = int((mask.astype(bool) != target.astype(bool)).sum())
    return {
        'nominal_recipe': recipe.json(),
        'endpoint_all_met': bool(endpoint_ok),
        'endpoint_checks': checks,
        'contour': contour,
        'edited_pixels_vs_target': edited_pixels,
        '_overlay': overlay,
        '_labels': labels,
        '_resist': resist,
        '_valid': valid,
    }


def scan_evaluation(mask: np.ndarray, recipe: Recipe, pairs, *, row: int,
                    required_cd_nm: float, cd_tolerance_nm: float,
                    dose_low: float = 0.6, dose_high: float = 1.5,
                    focus_max_nm: float = 150.0) -> dict:
    """Run the existing 7x19 window with endpoint truth and summarize by indices."""
    win = focus_dose_window(mask.astype(float), np.ones(mask.shape, bool), recipe,
                            row=int(row), dose_low=dose_low, dose_high=dose_high,
                            focus_max=focus_max_nm, required_cd_nm=required_cd_nm,
                            cd_tolerance_nm=cd_tolerance_nm, endpoint_pairs=pairs)
    rows = win['rows']
    core_idx = [(iy, ix) for iy in (2, 3, 4) for ix in (7, 8, 9)]          # +-50 nm, +-0.05 dose
    near_idx = [(iy, ix) for iy in (1, 2, 3, 4, 5) for ix in range(5, 12)]  # +-100 nm, .85..1.15
    def cell(iy, ix):
        return rows[iy * 19 + ix]
    core9 = [cell(*k) for k in core_idx]
    near35 = [cell(*k) for k in near_idx]
    summary = {
        'tested': len(rows),
        'cd_accepted': int(sum(r['cd_accepted'] for r in rows)),
        'endpoint_cells_passed': int(sum(bool(r.get('endpoint_all_met')) for r in rows)),
        'usable_samples': int(sum(bool(r.get('usable')) for r in rows)),
        'core9_usable': int(sum(bool(r.get('usable')) for r in core9)),
        'core9_all_usable': all(bool(r.get('usable')) for r in core9),
        'near35_usable': int(sum(bool(r.get('usable')) for r in near35)),
        'near35_all_usable': all(bool(r.get('usable')) for r in near35),
        'focus_values_nm': win['focus_values'],
        'dose_values': win['dose_values'],
    }
    return {'window': win, 'rows': rows, 'summary': summary}


def rank_candidates(evals: list[dict], policy: str = 'balanced') -> list[dict]:
    """Rank evaluated candidates. Every policy keeps nominal endpoint truth as a hard gate."""
    def key(e):
        n = e['nominal']
        s = e['scan']['summary']
        xor = n['contour']['xor_pixels']
        edits = n['edited_pixels_vs_target']
        if policy == 'min-contour':
            return (0 if n['endpoint_all_met'] else 1,
                    0 if s['core9_all_usable'] else 1,
                    xor, -s['usable_samples'], edits)
        if policy == 'max-window':
            return (0 if n['endpoint_all_met'] else 1,
                    -s['usable_samples'], xor, edits)
        # balanced: truthful nominal gate + adjacent core, then wider near-core
        # yield, full honest window yield, and finally contour damage.
        return (0 if n['endpoint_all_met'] else 1,
                0 if s['core9_all_usable'] else 1,
                -s['near35_usable'], -s['usable_samples'], xor, edits)
    return sorted(evals, key=key)


def evaluate_candidate(cand: Candidate, target, target_support, recipe, pairs,
                        pitch_nm, scan_kwargs) -> dict:
    nominal = nominal_evaluation(cand.mask, target, target_support, recipe, pairs, pitch_nm)
    scan = scan_evaluation(cand.mask, recipe, pairs, **scan_kwargs)
    return {'candidate': cand, 'nominal': nominal, 'scan': scan}


def greedy_polish(mask0: np.ndarray, target: np.ndarray, pairs, recipe: Recipe,
                  *, probe_points=((0.0, 1.0), (-50.0, 1.0), (50.0, 1.0),
                                   (0.0, 0.95), (0.0, 1.05), (-50.0, 0.95),
                                   (50.0, 1.05), (-50.0, 1.05), (50.0, 0.95)),
                  max_rounds: int = 4) -> np.ndarray:
    """Best-improvement binary toggle search on corridor pixels (general fallback).

    Scores topology only on a nine-point adjacent probe during the search; the
    caller re-runs the full 133-cell scan for the polished mask. Used when the
    parametric family cannot satisfy the nominal constraints.
    """
    from dataclasses import replace as dc_replace
    # Candidate pixels: corridor bands around every constraint geometry.
    zone = np.zeros_like(target, dtype=bool)
    for p in pairs:
        if p['relation'] == 'connect':
            zone |= connect_corridor_zone(target, p, 6)
        else:
            zone |= isolate_barrier_zone(target, p, 4)
    candidates = np.argwhere(zone)  # (y, x)
    m = mask0.astype(np.uint8).copy()

    def topology_score(mm):
        total = 0
        for f, d in probe_points:
            trial = dc_replace(recipe, focus_nm=float(f), dose=float(d))
            res = expose(mm.astype(float), np.ones(mm.shape, bool), trial)
            checks, _ = endpoint_relations(res['resist'], res['support'], pairs)
            total += sum(c['requirement_met'] for c in checks)
        return total

    best_score = topology_score(m)
    for _ in range(max_rounds):
        improved = False
        best_toggle = None
        best_new_score = best_score
        for y, x in candidates:
            trial_m = m.copy()
            trial_m[y, x] = 1 - int(trial_m[y, x])
            score = topology_score(trial_m)
            if score > best_new_score or (score == best_new_score and
                                          int((trial_m != target).sum()) < int((m != target).sum())):
                best_new_score = score
                best_toggle = (int(y), int(x))
        if best_toggle is None or best_new_score <= best_score:
            break
        y, x = best_toggle
        m[y, x] = 1 - int(m[y, x])
        best_score = best_new_score
        improved = True
        if best_score == len(pairs) * len(probe_points):
            break
    # Redundancy removal: revert edits that no longer help the probe score.
    for y, x in np.argwhere(m != target):
        trial_m = m.copy()
        trial_m[y, x] = int(target[y, x])
        if topology_score(trial_m) >= best_score:
            m = trial_m
    return (m >= 0.5).astype(np.uint8)


def auto_synthesize(target_gray, target_support, pairs, recipe: Recipe, *,
                    pitch_nm: float = 20.0, row: int = 68,
                    required_cd_nm: float = 700.0, cd_tolerance_nm: float = 60.0,
                    policy: str = 'balanced', run_polish: bool = True) -> dict:
    """Run the full reusable synthesis and return the adopted mask plus evidence.

    Returns a JSON-safe report dict with the chosen mask embedded as an ndarray
    under ``result['mask']`` (and ``result['report']`` JSON-safe).
    """
    target = binary_target(target_gray)
    pairs = parse_endpoint_pairs(pairs, target.shape)
    validate_endpoint_evidence(target, target_support, pairs)
    scan_kwargs = dict(row=row, required_cd_nm=required_cd_nm, cd_tolerance_nm=cd_tolerance_nm)
    cands = family_candidates(target, pairs)
    evals = [evaluate_candidate(c, target, target_support, recipe, pairs, pitch_nm, scan_kwargs)
             for c in cands]
    ranked = rank_candidates(evals, policy)
    chosen_eval = ranked[0]
    polished = None
    if not chosen_eval['nominal']['endpoint_all_met'] and run_polish:
        polished = greedy_polish(chosen_eval['candidate'].mask, target, pairs, recipe)
        pc = Candidate(name='greedy-polished', mask=polished, kind='greedy-polish')
        pe = evaluate_candidate(pc, target, target_support, recipe, pairs, pitch_nm, scan_kwargs)
        evals.append(pe)
        ranked = rank_candidates(evals, policy)
        chosen_eval = ranked[0]
    report = build_report(target, pairs, recipe, chosen_eval, ranked, evals, policy)
    return {'mask': chosen_eval['candidate'].mask, 'report': report,
            'ranked': [c['candidate'].name for c in ranked], 'polished': polished is not None}


def _json_safe(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    return obj


def candidate_summary(e: dict) -> dict:
    n, s = e['nominal'], e['scan']['summary']
    return {'name': e['candidate'].name, 'kind': e['candidate'].kind, 'knobs': e['candidate'].knobs,
            'nominal_endpoint_all_met': n['endpoint_all_met'],
            'nominal_checks': n['endpoint_checks'],
            'contour': {k: v for k, v in n['contour'].items()},
            'edited_pixels_vs_target': n['edited_pixels_vs_target'],
            'scan': s}


def build_report(target, pairs, recipe, chosen_eval, ranked, evals, policy) -> dict:
    by_name = {e['candidate'].name: e for e in evals}
    ranking = [candidate_summary(by_name[c['candidate'].name]) for c in ranked]
    return _json_safe({
        'format': 'maskdose-endpoint-synthesis-v1',
        'coordinate_convention': '[x=column,y=row], origin top-left; 4-neighbour connectivity',
        'target_shape': list(target.shape), 'pitch_nm': recipe.pitch_nm,
        'recipe': recipe.json(), 'pairs': pairs, 'policy': policy,
        'chosen': candidate_summary(chosen_eval),
        'ranking': ranking,
        'model_note': 'All relations are recalculated with the MaskDose Gaussian PSF + threshold surrogate; '
                      'no connectivity is inferred from the nominal point or component totals.',
    })


def write_mask_png(mask: np.ndarray, path) -> Path:
    m = np.asarray(mask)
    if set(np.unique(m)).issubset({0, 1}) is False:
        raise SynthError('Adopted mask must contain only the two states 0 and 1')
    raw = png(m.astype(float))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    return path


def write_scan_csv(scan_rows: list[dict], path) -> Path:
    import csv
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for r in scan_rows:
        row = {}
        for k, v in r.items():
            if isinstance(v, list):
                row[k] = ';'.join(f'{float(x):g}' for x in v)
            else:
                row[k] = v
        rows.append(row)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='', encoding='utf-8-sig') as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return path


def render_grid_png(win: dict, path, *, title: str = '') -> Path:
    """Render the 7x19 scan grids as a compact PNG (usable / CD / endpoint)."""
    from PIL import Image, ImageDraw
    cell = 26
    pad_l, pad_t = 70, 46
    w = max(pad_l + 19 * cell + 20, 940)
    h = pad_t + 7 * cell + 60
    img = Image.new('RGB', (w, h), 'white')
    d = ImageDraw.Draw(img)
    d.text((8, 8), title or 'Focus (rows, -150..150 nm) x Dose (cols, 0.60..1.50)', fill='black')
    fv = win['focus_values']; dv = win['dose_values']
    cd = win['cd_grid']; ep = win.get('endpoint_grid'); use = win['usable_grid']
    for iy, f in enumerate(fv):
        d.text((8, pad_t + iy * cell + 7), f'{f:+.0f}', fill='black')
    for ix, dval in enumerate(dv):
        d.text((pad_l + ix * cell + 4, pad_t - 18), f'{dval:.2f}', fill='black')
    for iy in range(7):
        for ix in range(19):
            x0 = pad_l + ix * cell; y0 = pad_t + iy * cell
            if use is not None and use[iy, ix] >= 0.5:
                color = (46, 158, 99)      # green: CD + endpoints
            elif cd[iy, ix] >= 0.5 and (ep is None or ep[iy, ix] >= 0.5):
                color = (230, 230, 230)    # neutral
            elif cd[iy, ix] >= 0.5:
                color = (240, 190, 60)     # amber: CD only
            elif ep is not None and ep[iy, ix] >= 0.5:
                color = (90, 150, 230)     # blue: endpoints only
            else:
                color = (214, 84, 72)      # red: neither
            d.rectangle([x0, y0, x0 + cell - 2, y0 + cell - 2], fill=color, outline=(60, 60, 60))
    legend = [('usable CD+endpoints', (46, 158, 99)), ('CD accepted only', (240, 190, 60)),
              ('endpoints only', (90, 150, 230)), ('neither', (214, 84, 72))]
    x = pad_l
    y = pad_t + 7 * cell + 14
    for label, color in legend:
        d.rectangle([x, y, x + 14, y + 14], fill=color, outline=(60, 60, 60))
        d.text((x + 20, y + 1), label, fill='black')
        x += 20 + 10 + len(label) * 7 + 26
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    img.save(path, format='PNG')
    return path
