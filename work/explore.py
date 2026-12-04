import sys, json
sys.path.insert(0, '/workspace')
import numpy as np
from scipy.ndimage import label
from maskdose.model import Recipe
from maskdose.engine import expose, cd, contour_compare

# Recreate the exact MD-01 teaching target bytes/array as web.py does
target=np.zeros((96,128),bool)
target[16:44,12:42]=1; target[28:31,42:76]=1; target[16:44,76:108]=1
target[56:84,18:53]=1; target[56:84,56:95]=1
M=target.astype(float)
support=np.ones_like(M,bool)
r=Recipe()  # pitch20 sigma2.5 focus0 scale150 dose1 thr.5 diff0 clear
print('recipe', r.json())
res=expose(M,support,r)
R=res['resist'].astype(bool); valid=res['support']
print('valid all?', valid.all(), 'valid sum', valid.sum())
lab,n=label(R)
print('developed components', n)
pts={'A1':(24,28),'A2':(92,28),'B1':(30,68),'B2':(74,68)}
for k,(x,y) in pts.items():
    print(k,(x,y),'target=',bool(target[y,x]),'cleared=',bool(R[y,x]),'valid=',bool(valid[y,x]),'label=',int(lab[y,x]))
print('connect top pair same label?', lab[28,24]==lab[28,92], lab[28,24], lab[28,92])
print('isolate bottom pair same label?', lab[68,30]==lab[68,74], lab[68,30], lab[68,74])
# latent profiles
np.set_printoptions(precision=3, suppress=True, linewidth=200)
print('latent row y=29 x=38..80:')
print(np.round(res['latent'][29,38:81],3))
print('latent col x=54 y=56..83:')
print(np.round(res['latent'][56:84,54],3))
print('cleared row y=28 x=40..78:', ''.join('#' if R[28,x] else '.' for x in range(40,78)))
print('cleared row y=29 x=40..78:', ''.join('#' if R[29,x] else '.' for x in range(40,78)))
print('cleared row y=30 x=40..78:', ''.join('#' if R[30,x] else '.' for x in range(40,78)))
print('cleared row y=68 x=50..58:', ''.join('#' if R[68,x] else '.' for x in range(50,59)))
sec=cd(R.astype(float),valid,68,20.0)
print('CD row68:', json.dumps(sec['segments']))
cc,ov,signed=contour_compare(R,target,valid&support,20.0)
print('contour vs target:', json.dumps(cc))
