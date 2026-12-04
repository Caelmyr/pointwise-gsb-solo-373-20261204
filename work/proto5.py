import sys, json
sys.path.insert(0,'/workspace')
import numpy as np
from dataclasses import replace
from maskdose.model import Recipe
from maskdose.engine import expose, cd
from maskdose.model import label

target=np.zeros((96,128),bool)
target[16:44,12:42]=1; target[28:31,42:76]=1; target[16:44,76:108]=1
target[56:84,18:53]=1; target[56:84,56:95]=1
T=target; ONES=np.ones_like(T); r0=Recipe()
PAIRS=[{'relation':'connect','a':[24,28],'b':[92,28]},{'relation':'isolate','a':[30,68],'b':[74,68]}]

def mk(bridge, cuts):
    M=T.astype(float).copy()
    x0,y0,x1,y1,v=bridge; M[y0:y1,x0:x1]=v
    for (gx0,gy0,gx1,gy1,gv) in cuts: M[gy0:gy1,gx0:gx1]=gv
    return (M>=.5).astype(np.uint8)

def rels(R,v):
    lab,n=label(R); out=[]
    for p in PAIRS:
        ax,ay=p['a']; bx,by=p['b']
        ao,bo=bool(R[ay,ax]&v[ay,ax]),bool(R[by,bx]&v[by,bx])
        same=bool(lab[ay,ax] and lab[ay,ax]==lab[by,bx])
        conn=ao and bo and same
        met=conn if p['relation']=='connect' else (ao and bo and not same)
        out.append(met)
    return out

def scan(M,row=68):
    fv=np.linspace(-150,150,7); dv=np.linspace(.6,1.5,19); cells=[]
    for iy,f in enumerate(fv):
        for ix,d in enumerate(dv):
            tr=replace(r0,dose=float(d),focus_nm=float(f))
            res=expose(M.astype(float),ONES,tr); R=res['resist'].astype(bool); v=res['support']
            sec=cd(R.astype(float),v,row,20.0)
            segs=[s for s in sec['segments'] if s['bounded']]
            cl=min(segs,key=lambda s:abs(s['width_nm']-700)) if segs else None
            cdok=cl is not None and abs(cl['width_nm']-700)<=60
            ep=all(rels(R,v)); use=cdok and ep
            cells.append(dict(iy=iy,ix=ix,f=float(f),d=round(float(d),3),cd=cl['width_nm'] if cl else None,cdok=cdok,ep=ep,use=use))
    return cells

variants={
 'sym_e1_w7 (reference hint)': mk((42,26,76,33,1),[(51,56,58,84,0)]),
 'asym700_w7 gap[53,60)': mk((42,26,76,33,1),[(53,56,60,84,0)]),
 'asym680_740_w7 gap[52,59)': mk((42,26,76,33,1),[(52,56,59,84,0)]),
 'asym700_w6 bridge[26,32)': mk((42,26,76,32,1),[(53,56,60,84,0)]),
 'asym700_w5 bridge[27,32)': mk((42,27,76,32,1),[(53,56,60,84,0)]),
 'asym700_w8 bridge[25,33)': mk((42,25,76,33,1),[(53,56,60,84,0)]),
 'asym_g6 gap[53,59) w7': mk((42,26,76,33,1),[(53,56,59,84,0)]),
 'asym_g8 gap[53,61) w7': mk((42,26,76,33,1),[(53,56,61,84,0)]),
}
for name,M in variants.items():
    res=expose(M.astype(float),ONES,r0); R=res['resist'].astype(bool)
    nom=rels(R,res['support'])
    xor=int((R^T).sum()) if R.shape==T.shape else -1
    miss=int((T&~R).sum()); extra=int((R&~T).sum())
    cs=scan(M)
    ncd=sum(c['cdok'] for c in cs); nep=sum(c['ep'] for c in cs); nu=sum(c['use'] for c in cs)
    print(f'{name:34s} nom={nom} xor={xor:4d} miss={miss:4d} extra={extra:4d} | cd={ncd:3d} ep={nep:3d} use={nu:3d}')
    if name.startswith('asym700_w7'):
        for iy in range(7):
            row=[c for c in cs if c['iy']==iy]
            print('   f=%6.0f '%row[0]['f']+''.join('U' if c['use'] else ('c' if c['cdok'] else ('e' if c['ep'] else '.')) for c in row))
        print('   CD row f=0:', [(c['d'],c['cd']) for c in cs if c['iy']==3])
        json.dump(cs,open('/workspace/work/asym700_scan.json','w'))
