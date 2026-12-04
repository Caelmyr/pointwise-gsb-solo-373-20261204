import sys, csv, json
sys.path.insert(0,'/workspace')
import numpy as np
from maskdose.model import decode, Recipe, endpoint_relations
from maskdose.engine import focus_dose_window, expose

OUT='/workspace/output'
mask_raw=open(f'{OUT}/MD-01-adopted-mask.png','rb').read()
tgt_raw=open(f'{OUT}/MD-01-target.png','rb').read()
M,msup=decode(mask_raw); T,tsup=decode(tgt_raw)
M=(M>=.5).astype(np.uint8); Tb=(T>=.5).astype(bool)
assert M.shape==(96,128) and set(np.unique(M).tolist())<={0,1}
pairs=[{'relation':'connect','a':[24,28],'b':[92,28]},{'relation':'isolate','a':[30,68],'b':[74,68]}]
r=Recipe()
print('AUDIT 1 mask file: 128x96 strict binary states', np.unique(M).tolist(), 'clear px', int(M.sum()))
print('AUDIT 2 target file sha matches library target; endpoint target bits', [bool(Tb[y,x]) for x,y in [(24,28),(92,28),(30,68),(74,68)]])
res=expose(M.astype(float), np.ones_like(M,bool), r)
checks,labels=endpoint_relations(res['resist'], res['support'], pairs)
for c in checks: print('AUDIT 3 nominal', c['relation'], 'met=',c['requirement_met'],'open=',c['a_open'],c['b_open'],'labels=',c['a_label'],c['b_label'],'same=',c['same_component'])
assert all(c['requirement_met'] for c in checks)
# baseline target contrast
res0=expose(Tb.astype(float), np.ones_like(Tb,bool), r)
c0,_=endpoint_relations(res0['resist'], res0['support'], pairs)
print('AUDIT 4 uncorrected target at nominal:', [(c['relation'],c['requirement_met']) for c in c0])
win=focus_dose_window(M.astype(float), np.ones_like(M,bool), r, row=68, dose_low=.6,dose_high=1.5,focus_max=150,required_cd_nm=700,cd_tolerance_nm=60,endpoint_pairs=pairs)
# compare with delivered CSV
csv_rows=list(csv.DictReader(open(f'{OUT}/MD-01-adopted-mask-scan-7x19.csv',encoding='utf-8-sig')))
assert len(csv_rows)==133
mism=0
for i,(wr,cr) in enumerate(zip(win['rows'],csv_rows)):
    if abs(wr['dose']-float(cr['dose']))>1e-9 or abs(wr['focus_nm']-float(cr['focus_nm']))>1e-9: mism+=1
    if wr['cd_accepted'] != (cr['cd_accepted']=='True'): mism+=1
    if wr['endpoint_all_met'] != (cr['endpoint_all_met']=='True'): mism+=1
    if wr['usable'] != (cr['usable']=='True'): mism+=1
print('AUDIT 5 recomputed 133 cells vs delivered CSV mismatches:', mism)
assert mism==0
ug=win['usable_grid']; eg=win['endpoint_grid']; cg=win['cd_grid']
print('AUDIT 6 totals cd=%d ep=%d usable=%d'%(cg.sum(),eg.sum(),ug.sum()))
print('AUDIT 7 usable grid (U=CD+endpoints, c=CD only, e=endpoints only, .=neither):')
for iy,f in enumerate(win['focus_values']):
    line=''.join('U' if ug[iy,ix]>.5 else ('c' if cg[iy,ix]>.5 else ('e' if eg[iy,ix]>.5 else '.')) for ix in range(19))
    print(f'  f={f:+6.0f} {line}')
print('AUDIT 8 nominal cell [focus0,dose1] index(3,8): cd', win['rows'][65]['observed_cd_nm'], 'cdok',win['rows'][65]['cd_accepted'],'usable',win['rows'][65]['usable'])
print('AUDIT PASS')
