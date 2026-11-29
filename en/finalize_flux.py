"""finalize_flux.py — mark invalid points, keep only true stationary points, generate plots"""
import numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

res=json.load(open('results2/flux_vacua.json'))
for k,v in res.items():
    g=np.linalg.norm(v['cross']['grad']); m=v['cross']['m2']
    v['valid']=bool(g<1e-6 and all(x>0 for x in m))
    v['grad_norm']=float(g)
    v['boundary_hit']=bool(min(v['cross']['y'])<0.905 or max(v['cross']['y'])>7.9)
json.dump(res,open('results2/flux_vacua.json','w'),indent=2)

valid=[k for k in res if res[k]['valid']]
W=np.array([float(k) for k in valid])
Vc=np.array([res[k]['cross']['V'] for k in valid])
dV=np.array([res[k]['DeltaV'] for k in valid])
y1=np.array([res[k]['cross']['y'][0] for k in valid])
y2=np.array([res[k]['cross']['y'][1] for k in valid])
mlo=np.array([res[k]['cross']['m2'][0] for k in valid])
mhi=np.array([res[k]['cross']['m2'][1] for k in valid])

fig,ax=plt.subplots(2,2,figsize=(12,9))
ax[0,0].plot(W,y1,'o-',label='$y_1$');ax[0,0].plot(W,y2,'s-',label='$y_2$')
ax[0,0].set_title('Vacuum position vs $W_0$ (with cross instantons)');ax[0,0].set_xlabel('$W_0$');ax[0,0].legend();ax[0,0].grid(alpha=.3)
ax[0,1].plot(W,Vc,'o-',color='darkred');ax[0,1].set_title('AdS$_4$ vacuum energy $V$');ax[0,1].set_xlabel('$W_0$');ax[0,1].set_ylabel('$V$');ax[0,1].grid(alpha=.3)
ax[1,0].plot(W,dV,'o-',color='darkgreen');ax[1,0].set_yscale('log');ax[1,0].set_title('Cross-instanton shift $\\Delta V$ (with - without)');ax[1,0].set_xlabel('$W_0$');ax[1,0].grid(alpha=.3)
ax[1,1].plot(W,mlo,'o-',label='$m_1^2$');ax[1,1].plot(W,mhi,'s-',label='$m_2^2$')
ax[1,1].set_yscale('log');ax[1,1].set_title('Mass eigenvalues (all positive = stable AdS$_4$)');ax[1,1].set_xlabel('$W_0$');ax[1,1].legend();ax[1,1].grid(alpha=.3)
plt.tight_layout();plt.savefig('results2/flux_vacua.png',dpi=130)
print('valid points:',valid)
for k in valid:
    v=res[k]
    print(f"W0={k}: y=({v['cross']['y'][0]:.4f},{v['cross']['y'][1]:.4f}) V={v['cross']['V']:.4e} "
          f"dV={v['DeltaV']:.3e} m2=({v['cross']['m2'][0]:.3e},{v['cross']['m2'][1]:.3e})")
print('saved results2/flux_vacua.png')
