import sys, json
sys.path.insert(0, '/workspace')
import numpy as np
from scipy.ndimage import label, binary_dilation, distance_transform_edt
from dataclasses import replace
from maskdose.model import Recipe
from maskdose.engine import expose, cd

target = np.zeros((96,128), bool)
target[16:44,12:42]=1; target[28:31,42:76]=1; target[16:44,76:108]=1
target[56:84,18:53]=1; target[56:84,56:95]=1
T=target; ONES=np.ones_like(T)
PAIRS=[{'relation':'connect','a':(24,28),'b':(92,28)},{'relation':'isolate','a':(30,68),'b':(74,68)}]
r0=Recipe()

def make_mask(w,e,center_y=29,x0=42,x1=76):
    M=T.copy().astype(float)
    if w>0:
        half=w//2
        ys=slice(center_y-half, center_y-half+w)
        M[ys,x0:x1]=1.0
    lt,nt=label(T)
    ca,cb=lt[68,30],lt[68,74]
    dcb=distance_transform_edt(lt!=cb); dca=distance_transform_edt(lt!=ca)
    F=((lt==ca)&(dcb<=4+1e-9))|((lt==cb)&(dca<=4+1e-9))
    Z=binary_dilation(F,structure=np.ones((3,3),bool),iterations=e) if e>0 else F
    M[Z]=0.0
    return (M>=.5).astype(np.uint8)

def rels(R):
    lab,n=label(R); out=[]
    for p in PAIRS:
        ax,ay=p['a']; bx,by=p['b']
        ao,bo=bool(R[ay,ax]),bool(R[by,bx])
        same=bool(lab[ay,ax] and lab[ay,ax]==lab[by,bx])
        conn=ao and bo and same
        met=conn if p['relation']=='connect' else (ao and bo and not same)
        out.append(dict(rel=p['relation'],ao=ao,bo=bo,same=same,met=met,la=int(lab[ay,ax]),lb=int(lab[by,bx])))
    return out

def scan(M,row=68):
    fv=np.linspace(-150,150,7); dv=np.linspace(.6,1.5,19)
    grid=[]
    for iy,f in enumerate(fv):
        rowcells=[]
        for ix,d in enumerate(dv):
            tr=replace(r0,dose=float(d),focus_nm=float(f))
            res=expose(M.astype(float),ONES,tr); R=res['resist'].astype(bool); v=res['support']
            sec=cd(R.astype(float),v,row,20.0)
            segs=[s for s in sec['segments'] if s['bounded']]
            cl=min(segs,key=lambda s:abs(s['width_nm']-700)) if segs else None
            cdok=cl is not None and abs(cl['width_nm']-700)<=60
            rr=rels(R); ep=all(r['met'] for r in rr)
            rowcells.append(dict(d=round(float(d),3),f=float(f),cd=cl['width_nm'] if cl else None,cdok=cdok,ep=ep,use=cdok and ep,rr=rr))
        grid.append(rowcells)
    return grid

for (w,e) in [(4,0),(4,1),(5,0),(5,1),(6,1),(5,2)]:
    M=make_mask(w,e)
    res=expose(M.astype(float),ONES,r0); R=res['resist'].astype(bool)
    miss=T&~R; extra=R&~T
    print(f'--- w={w} e={e}: mask ones={int(M.sum())} nom rels={rels(R)}')
    print('  missing coords (y,x):', list(zip(*np.where(miss)))[:40], '... count', int(miss.sum()))
    print('  extra coords count', int(extra.sum()))
    g=scan(M)
    ncd=sum(c['cdok'] for row in g for c in row)
    nep=sum(c['ep'] for row in g for c in row)
    nuse=sum(c['use'] for row in g for c in row)
    print(f'  SCAN cd_pass={ncd}/133 ep_pass={nep}/133 USABLE={nuse}/133')
    # print usable grid as chars rows focus -150..150, cols dose .6..1.5
    for iy,row in enumerate(g):
        print('   f=%5.0f '%row[0]['f'] + ''.join('U' if c['use'] else ('c' if c['cdok'] else ('e' if c['ep'] else '.')) for c in row))
    print('   doses: ' + ' '.join(f"{c['d']:.2f}" for c in g[3]))
