import sys, json, itertools
sys.path.insert(0, '/workspace')
import numpy as np
from scipy.ndimage import label, binary_dilation
from dataclasses import replace
from maskdose.model import Recipe
from maskdose.engine import expose, cd

target = np.zeros((96,128), bool)
target[16:44,12:42]=1; target[28:31,42:76]=1; target[16:44,76:108]=1
target[56:84,18:53]=1; target[56:84,56:95]=1
T = target
ONES = np.ones_like(T)

PAIRS = [
    {'relation':'connect','a':(24,28),'b':(92,28)},
    {'relation':'isolate','a':(30,68),'b':(74,68)},
]

def rels(R, valid):
    lab,n = label(R)
    out=[]
    for p in PAIRS:
        (ax,ay),(bx,by)=p['a'],p['b']
        ao,bo=bool(R[ay,ax]),bool(R[by,bx])
        same=bool(lab[ay,ax] and lab[ay,ax]==lab[by,bx])
        conn = ao and bo and same
        met = conn if p['relation']=='connect' else (ao and bo and not same)
        out.append((p['relation'], ao, bo, same, met, int(lab[ay,ax]), int(lab[by,bx])))
    return out

def scan(M, recipe, row=68, req=700, tol=60):
    fvals=np.linspace(-150,150,7); dvals=np.linspace(0.6,1.5,19)
    cells=[]
    for iy,f in enumerate(fvals):
        for ix,d in enumerate(dvals):
            tr=replace(recipe,dose=float(d),focus_nm=float(f))
            res=expose(M, ONES, tr)
            R=res['resist'].astype(bool); v=res['support']
            sec=cd(R.astype(float),v,row,20.0)
            segs=[s for s in sec['segments'] if s['bounded']]
            closest=min(segs,key=lambda s:abs(s['width_nm']-req)) if segs else None
            cdok=closest is not None and abs(closest['width_nm']-req)<=tol
            rr=rels(R,v)
            epok=all(r[4] for r in rr)
            cells.append(dict(iy=iy,ix=ix,f=float(f),d=float(d),
                cd=closest['width_nm'] if closest else None, cdok=cdok,
                ep=epok, usable=cdok and epok, rr=rr))
    return cells

def make_mask(tb_w, carve_e):
    M=T.copy().astype(float)
    # connect reinforcement: dilate centerline path at y=28 along bridge span x42..76 with square radius r
    # tb_w = total band width in rows (odd-ish), centered at y=29 (bridge center)
    if tb_w>0:
        half=tb_w//2
        ys=slice(29-half, 29-half+tb_w)
        M[ys, 42:76]=1.0
    # isolate widening: facing boundary set between bottom components
    lt,nt=label(T)
    ca,cb=lt[68,30],lt[68,74]
    from scipy.ndimage import distance_transform_edt
    dcb=distance_transform_edt(lt!=cb)  # distance to cb component
    face_a=(lt==ca)&(dcb<=4.0+1e-9)
    dca=distance_transform_edt(lt!=ca)
    face_b=(lt==cb)&(dca<=4.0+1e-9)
    F=face_a|face_b
    Z=binary_dilation(F, structure=np.ones((3,3),bool), iterations=carve_e) if carve_e>0 else F
    M[Z]=0.0
    return (M>=0.5).astype(float), Z, F

r0=Recipe()
print('=== family at nominal ===')
for w in [0,3,4,5,6,7,8]:
    for e in [0,1,2,3]:
        M,Z,F=make_mask(w,e)
        res=expose(M,ONES,r0); R=res['resist'].astype(bool); v=res['support']
        rr=rels(R,v)
        xor=int((R^T).sum()); miss=int((T&~R).sum()); extra=int((R&~T).sum())
        status=''.join('C' if r[4] else 'c' for r in rr)
        print(f'w={w} e={e} nompass={all(r[4] for r in rr)} {status} xor={xor} miss={miss} extra={extra} '
              f'rels={[(r[0],r[2],r[3],r[4]) for r in rr]}')
