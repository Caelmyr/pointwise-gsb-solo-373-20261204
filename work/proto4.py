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

def rect_mask(bridge=(42,26,76,33), gap=(51,56,58,84,0)):
    # exact semantics of /mask/api/source/<sid>/rectangle: a[y0:y1,x0:x1]=value
    M=T.astype(float).copy()
    x0,y0,x1,y1=bridge
    M[y0:y1,x0:x1]=1.0
    gx0,gy0,gx1,gy1,gv=gap
    M[gy0:gy1,gx0:gx1]=gv
    return (M>=.5).astype(np.uint8)

def rels(R):
    lab,n=label(R); out=[]
    for p in PAIRS:
        ax,ay=p['a']; bx,by=p['b']
        ao,bo=bool(R[ay,ax]),bool(R[by,bx])
        same=bool(lab[ay,ax] and lab[ay,ax]==lab[by,bx])
        conn=ao and bo and same
        met=conn if p['relation']=='connect' else (ao and bo and not same)
        out.append(dict(rel=p['relation'],met=met,same=same,ao=ao,bo=bo))
    return out

def scan(M,row=68):
    fv=np.linspace(-150,150,7); dv=np.linspace(.6,1.5,19)
    cells=[]
    for iy,f in enumerate(fv):
        for ix,d in enumerate(dv):
            tr=replace(r0,dose=float(d),focus_nm=float(f))
            res=expose(M.astype(float),ONES,tr); R=res['resist'].astype(bool); v=res['support']
            sec=cd(R.astype(float),v,row,20.0)
            segs=[s for s in sec['segments'] if s['bounded']]
            cl=min(segs,key=lambda s:abs(s['width_nm']-700)) if segs else None
            cdok=cl is not None and abs(cl['width_nm']-700)<=60
            rr=rels(R); ep=all(r['met'] for r in rr)
            cells.append(dict(iy=iy,ix=ix,focus=float(f),dose=round(float(d),4),
                cd_nm=cl['width_nm'] if cl else None,cd_ok=bool(cdok),ep_ok=bool(ep),
                usable=bool(cdok and ep),rr=rr))
    return cells

M=rect_mask()
print('adopted candidate = bridge rect [42,26,76,33]=1 + gap rect [51,56,58,84]=0')
print('mask unique values', np.unique(M), 'ones', int(M.sum()))
res=expose(M.astype(float),ONES,r0); R=res['resist'].astype(bool)
print('nominal rels', json.dumps(rels(R)))
print('xor', int((R^T).sum()),'miss',int((T&~R).sum()),'extra',int((R&~T).sum()))
cc_cells=scan(M)
ncd=sum(c['cd_ok'] for c in cc_cells); nep=sum(c['ep_ok'] for c in cc_cells); nu=sum(c['usable'] for c in cc_cells)
print(f'FULL SCAN cd={ncd}/133 ep={nep}/133 usable={nu}/133')
for iy in range(7):
    row=[c for c in cc_cells if c['iy']==iy]
    print(f"f={row[0]['focus']:7.1f} "+''.join('U' if c['usable'] else ('c' if c['cd_ok'] else ('e' if c['ep_ok'] else '.')) for c in row))
print('doses', [c['dose'] for c in cc_cells[:19]])
# neighborhood checks
for c in cc_cells:
    if abs(c['focus'])<=50 and 0.95-1e-9<=c['dose']<=1.05+1e-9:
        print('NB', c['focus'], c['dose'], 'cd', c['cd_nm'], c['cd_ok'], 'ep', c['ep_ok'], 'use', c['usable'], c['rr'])
# save cells json for later
import pathlib
pathlib.Path('/workspace/work/candidate_w7e1_scan.json').write_text(json.dumps(cc_cells,indent=1))
# compare a few variants counts
for name,mm in [
  ('w7e1', rect_mask()),
  ('w7e2', rect_mask(gap=(50,56,59,84,0))),
  ('w8e1', rect_mask(bridge=(42,25,76,33), gap=(51,56,58,84,0))),
  ('w6e1rect', rect_mask(bridge=(42,26,76,32), gap=(51,56,58,84,0))),
  ('w5e1rect', rect_mask(bridge=(42,27,76,32), gap=(51,56,58,84,0))),
  ('w7e0', rect_mask(gap=(52,56,57,84,0))),
]:
    cs=scan(mm)
    print(name, 'xor_nom', int((expose(mm.astype(float),ONES,r0)['resist'].astype(bool)^T).sum()),
          'cd',sum(c['cd_ok'] for c in cs),'ep',sum(c['ep_ok'] for c in cs),'use',sum(c['usable'] for c in cs))
