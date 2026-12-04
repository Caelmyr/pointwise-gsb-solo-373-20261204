from dataclasses import dataclass, asdict
import math
import re
import numpy as np
from scipy.ndimage import gaussian_filter, distance_transform_edt, label, binary_erosion
from PIL import Image, ImageOps
from io import BytesIO

class Invalid(ValueError):
    pass

def number(value, name, low, high):
    try:
        n = float(value)
    except (TypeError, ValueError):
        raise Invalid(f'{name} must be a number')
    if not math.isfinite(n) or not low <= n <= high:
        raise Invalid(f'{name} must be between {low} and {high}')
    return n

@dataclass(frozen=True)
class Recipe:
    pitch_nm: float = 20.0
    sigma_px: float = 2.5
    focus_nm: float = 0.0
    focus_scale_nm: float = 150.0
    dose: float = 1.0
    threshold: float = 0.5
    diffusion_px: float = 0.0
    tone: str = 'clear'

    @classmethod
    def read(cls, data):
        values = {}
        bounds = {'pitch_nm':(.1,10000), 'sigma_px':(.1,16), 'focus_nm':(-2000,2000),
                  'focus_scale_nm':(1,5000), 'dose':(.1,4), 'threshold':(.01,.99), 'diffusion_px':(0,8)}
        for key, (lo, hi) in bounds.items():
            values[key] = number(data.get(key, getattr(cls(), key)), key, lo, hi)
        values['tone'] = data.get('tone', 'clear')
        if values['tone'] not in ('clear', 'remain'):
            raise Invalid('tone must be clear or remain')
        return cls(**values)

    @property
    def optical_sigma(self):
        return self.sigma_px * math.sqrt(1 + (self.focus_nm / self.focus_scale_nm) ** 2)

    def json(self):
        return asdict(self)

def decode(raw):
    if len(raw) > 12*1024*1024:
        raise Invalid('Image exceeds 12 MiB')
    try:
        with Image.open(BytesIO(raw)) as src:
            if getattr(src, 'n_frames', 1) != 1:
                raise Invalid('Use single-frame images')
            src = ImageOps.exif_transpose(src)
            if min(src.size) < 16 or max(src.size) > 1024 or src.width*src.height > 750000:
                raise Invalid('Image must be 16–1024 pixels, at most 750,000 pixels')
            rgba = np.asarray(src.convert('RGBA'))
    except (OSError, Image.DecompressionBombError) as exc:
        raise Invalid('Cannot read this PNG/JPEG/TIFF image') from exc
    rgb = rgba[...,:3].astype(float)/255
    gray = rgb @ np.array([.2126,.7152,.0722])
    support = rgba[...,3] == 255
    return gray, support

def png(array, support=None, color=False):
    data = np.asarray(array)
    if data.ndim == 2:
        code = np.uint8(np.clip(data,0,1)*255)
        if support is None:
            image = Image.fromarray(code)
        else:
            image = Image.fromarray(np.dstack([code,code,code,np.uint8(support)*255]))
    else:
        image = Image.fromarray(np.uint8(np.clip(data,0,1)*255))
    b = BytesIO()
    image.save(b, format='PNG')
    return b.getvalue()

def aerial(mask, support, recipe):
    sigma = recipe.optical_sigma
    radiance = gaussian_filter(mask, sigma, mode='constant', cval=0)
    weight = gaussian_filter(support.astype(float), sigma, mode='constant', cval=0)
    # An optical footprint needs complete native support. Unseen transmission is
    # never re-normalized into an invented exposed pixel.
    valid = weight > 1-1e-6
    return radiance, valid

def expose(mask, support, recipe):
    intensity, valid = aerial(mask, support, recipe)
    latent = intensity * recipe.dose
    if recipe.diffusion_px:
        latent = gaussian_filter(latent, recipe.diffusion_px, mode='constant')
        valid &= gaussian_filter(valid.astype(float), recipe.diffusion_px, mode='constant') > 1-1e-6
    cleared = (latent >= recipe.threshold) & valid
    resist = cleared if recipe.tone == 'clear' else ~cleared & valid
    return {'aerial':intensity, 'latent':latent, 'resist':resist.astype(float), 'support':valid}

def boundary(mask, support):
    inside = np.asarray(mask, bool) & support
    return inside & ~binary_erosion(inside, border_value=0)

def geometry(mask, support, pitch):
    b = np.asarray(mask, bool) & support
    lab, n = label(b)
    rows = []
    for ident in range(1,n+1):
        yy, xx = np.where(lab == ident)
        if not len(xx):
            continue
        rows.append({'id':ident,'area_nm2':int(len(xx))*pitch*pitch,
                     'left_px':int(xx.min()),'top_px':int(yy.min()),'right_px':int(xx.max()+1),'bottom_px':int(yy.max()+1),
                     'touches_unknown':bool(np.any(yy==0) or np.any(xx==0) or np.any(yy==b.shape[0]-1) or np.any(xx==b.shape[1]-1) or any(np.any(~support[np.clip(yy+dy,0,b.shape[0]-1),np.clip(xx+dx,0,b.shape[1]-1)]) for dy,dx in [(-1,0),(1,0),(0,-1),(0,1)]))})
    return {'components':n,'area_nm2':int(b.sum())*pitch*pitch,'objects':rows,'measured_pixels':int(support.sum())}, lab

def cd(mask, support, row, pitch):
    y = int(number(row, 'row', 0, mask.shape[0]-1))
    bits = np.asarray(mask[y],bool) & support[y]
    changes = np.diff(np.r_[False,bits,False].astype(int))
    starts, ends = np.where(changes==1)[0], np.where(changes==-1)[0]
    runs=[]
    for x0,x1 in zip(starts,ends):
        known = x0>0 and x1<mask.shape[1] and support[y,x0-1] and support[y,x1]
        runs.append({'start_px':int(x0),'end_px':int(x1),'width_nm':float((x1-x0)*pitch),'bounded':bool(known)})
    return {'row_px':y,'segments':runs,'supported_pixels':int(support[y].sum())}

def contour_compare(actual, target, support, pitch):
    aa,tt = np.asarray(actual,bool)&support,np.asarray(target,bool)&support
    ba,bt = boundary(aa,support),boundary(tt,support)
    distance = distance_transform_edt(~bt)*pitch
    delta = distance_transform_edt(~ba)*pitch
    va,vb = distance[ba],delta[bt]
    union = aa|tt
    signed = (distance_transform_edt(~tt)-distance_transform_edt(tt))*pitch
    report = {'xor_pixels':int((aa^tt).sum()),'intersection_over_union':float((aa&tt).sum()/max(1,union.sum())),
              'actual_edge_to_target_max_nm':float(va.max()) if len(va) else None,
              'target_edge_to_actual_max_nm':float(vb.max()) if len(vb) else None,
              'actual_edge_mean_nm':float(va.mean()) if len(va) else None,
              'missing_target_pixels':int((tt&~aa).sum()),'extra_pixels':int((aa&~tt).sum())}
    overlay = np.zeros((*aa.shape,3),float)
    overlay[...,0]=aa&~tt;overlay[...,1]=aa&tt;overlay[...,2]=tt&~aa
    return report, overlay, signed

def mask_rules(mask,support,pitch,width_nm,gap_nm):
    binary=(mask>=.5)&support
    inside=distance_transform_edt(binary)*2*pitch
    outside=distance_transform_edt(~binary)*2*pitch
    thin=binary&(inside<width_nm)
    narrow=~binary&support&(outside<gap_nm)
    # Distance samples are a local screening indicator, not full vector DRC.
    return {'thin_foreground_pixels':int(thin.sum()),'nearby_background_pixels':int(narrow.sum()),
            'width_nm':width_nm,'gap_nm':gap_nm,'method':'twice Euclidean distance to opposite raster class; edge samples included'},np.dstack([thin,narrow,np.zeros_like(thin)]).astype(float)

def line_profile(planes, support, y):
    y=int(number(y,'row',0,support.shape[0]-1))
    return [{'x_px':x,'row_px':y,'supported':bool(support[y,x]),**{k:float(v[y,x]) if support[y,x] else None for k,v in planes.items()}} for x in range(support.shape[1])]

CONNECT_WORDS = {'connect','connected','link','joined','join','c','conn','connection'}
ISOLATE_WORDS = {'isolate','isolated','separate','separated','disconnect','disconnected','gap','i','iso'}

def parse_endpoint_text(text, shape):
    """Parse the compact endpoint syntax used by the workbench field/CLI.

    Example: ``C 24,28-92,28; I 30,68-74,68``
    Constraints are separated by ``;`` or newline; each starts with C/connect or
    I/isolate and contains ``x1,y1-x2,y2`` (coordinates are x=column,y=row).
    """
    if text is None:
        return []
    if not isinstance(text, str):
        raise Invalid('endpoint text must be a string')
    height, width = int(shape[0]), int(shape[1])
    pairs=[]
    for chunk in str(text).replace('\n', ';').split(';'):
        chunk=chunk.strip()
        if not chunk:
            continue
        mhead = re.match(r'^\s*(connect|isolate|c|i)\b\s*[:：]?\s*(.*)$', chunk, re.IGNORECASE)
        if mhead:
            head, body = mhead.group(1), mhead.group(2).strip()
        else:
            head, body = 'connect', chunk
        body = body.replace('(', ' ').replace(')', ' ')
        rel = str(head).strip().lower()
        if rel in CONNECT_WORDS:
            rel = 'connect'
        elif rel in ISOLATE_WORDS:
            rel = 'isolate'
        else:
            raise Invalid(f'Endpoint constraint {chunk!r} must start with C/connect or I/isolate')
        num = r'(-?\d+(?:\.\d+)?)'
        # Preferred grammar: x1,y1-x2,y2 where the hyphen is the pair separator.
        match = re.search(num + r'\s*,\s*' + num + r'\s*[-–—]\s*' + num + r'\s*,\s*' + num, body)
        if not match:  # also accept the fully comma-separated x1,y1,x2,y2 form
            match = re.search(num + r'\s*,\s*' + num + r'\s*,\s*' + num + r'\s*,\s*' + num, body)
        if not match:
            raise Invalid(f'Endpoint constraint {chunk!r} needs coordinates x1,y1-x2,y2')
        x1, y1, x2, y2 = (int(round(float(match.group(i)))) for i in range(1, 5))
        for x, y in ((x1, y1), (x2, y2)):
            if not (0 <= x < width and 0 <= y < height):
                raise Invalid(f'Endpoint ({x},{y}) is outside the {width}x{height} grid')
        pairs.append({'relation': rel, 'a': [x1, y1], 'b': [x2, y2]})
    return pairs

def parse_endpoint_pairs(value, shape):
    """Normalize endpoint constraints to [{'relation','a':[x,y],'b':[x,y]}, ...].

    Pixel coordinates are (x=column, y=row), origin at the top-left, matching the
    native pixel probe. Accepts structured JSON from the workbench, the compact
    text syntax, or the same list shape used by the synthesis CLI.
    """
    if value is None:
        return []
    if isinstance(value, str):
        return parse_endpoint_text(value, shape)
    if not isinstance(value, (list, tuple)):
        raise Invalid('endpoint_pairs must be a list of {relation,a,b}')
    height, width = int(shape[0]), int(shape[1])
    pairs=[]
    for i, item in enumerate(value):
        if isinstance(item, dict):
            rel = item.get('relation', 'connect')
            a, b = item.get('a'), item.get('b')
        elif isinstance(item, (list, tuple)) and len(item) == 3:
            rel, a, b = item
        else:
            raise Invalid(f'endpoint pair {i} must be {{relation, a:[x,y], b:[x,y]}}')
        rel = str(rel).strip().lower()
        if rel in CONNECT_WORDS:
            rel = 'connect'
        elif rel in ISOLATE_WORDS:
            rel = 'isolate'
        else:
            raise Invalid(f'endpoint pair {i} relation must be connect or isolate, got {rel!r}')
        def xy(point, label):
            if not isinstance(point, (list, tuple)) or len(point) != 2:
                raise Invalid(f'endpoint pair {i} {label} must be [x, y]')
            x = int(number(point[0], f'endpoint {i} {label} x', 0, width-1))
            y = int(number(point[1], f'endpoint {i} {label} y', 0, height-1))
            return [x, y]
        pairs.append({'relation': rel, 'a': xy(a, 'a'), 'b': xy(b, 'b')})
    return pairs

def endpoint_relations(resist, support, pairs):
    """Verify the real 4-neighbour relation of endpoint coordinates.

    scipy.ndimage.label's default structuring element is connectivity 1 (the
    four orthogonal neighbours in 2-D), so a diagonal touch never merges two
    openings. Every result here comes from a freshly developed raster; there is
    no inference from nominal settings or total component counts.
    """
    opened = np.asarray(resist, bool) & np.asarray(support, bool)
    labels, count = label(opened)
    checks=[]
    for i, pair in enumerate(pairs):
        ax, ay = pair['a']
        bx, by = pair['b']
        a_open = bool(opened[ay, ax])
        b_open = bool(opened[by, bx])
        la = int(labels[ay, ax])
        lb = int(labels[by, bx])
        same = bool(la != 0 and la == lb)
        connected = a_open and b_open and same
        want_connect = pair['relation'] == 'connect'
        met = connected if want_connect else (a_open and b_open and not same)
        checks.append({'pair_index': i, 'relation': pair['relation'],
                       'a_xy': [int(ax), int(ay)], 'b_xy': [int(bx), int(by)],
                       'a_open': a_open, 'b_open': b_open,
                       'a_label': la, 'b_label': lb, 'same_component': same,
                       'connected': connected, 'requirement_met': bool(met)})
    return checks, labels
