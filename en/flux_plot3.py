"""flux_plot3.py — make plots from the clean KKLT scan results"""
import numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

res=json.load(open('results2/flux_vacua.json'))
W=np.array([float(k) for k in res.keys()])
Vc=np.array([res[k]['cross']['V'] for k in res.keys()])
dy=np.array([res[k]['dy'][1] for k in res.keys()])
dV=np.array([res[k]['DeltaV'] for k in res.keys()])
y1=np.array([res[k]['cross']['y'][0] for k in res.keys()])
y2=np.array([res[k]['cross']['y'][1] for k in res.keys()])
mlo=np.array([res[k]['cross']['m2'][0] for k in res.keys()])
mhi=np.array([res[k]['cross']['m2'][1] for k in res.keys()])

fig,ax=plt.subplots(2,2,figsize=(12,9))
ax[0,0].plot(W,y1,'o-',label='$y_1$');ax[0,0].plot(W,y2,'s-',label='$y_2$')
ax[0,0].set_title('Vacuum position vs $W_0$ (cross instantons)');ax[0,0].set_xlabel('$W_0$');ax[0,0].legend();ax[0,0].grid(alpha=.3)
ax[0,1].plot(W,Vc,'o-',color='darkred');ax[0,1].set_title('AdS vacuum energy $V$');ax[0,1].set_xlabel('$W_0$');ax[0,1].set_ylabel('$V$');ax[0,1].grid(alpha=.3)
ax[1,0].plot(W,dV,'o-',color='darkgreen');ax[1,0].set_yscale('log');ax[1,0].set_title('Cross-instanton effect $\\Delta V$ (with - without)');ax[1,0].set_xlabel('$W_0$');ax[1,0].grid(alpha=.3)
ax[1,1].plot(W,mlo,'o-',label='$m_1^2$');ax[1,1].plot(W,mhi,'s-',label='$m_2^2$')
ax[1,1].set_yscale('log');ax[1,1].set_title('Mass spectrum (both positive = stable AdS$_4$)');ax[1,1].set_xlabel('$W_0$');ax[1,1].legend();ax[1,1].grid(alpha=.3)
plt.tight_layout();plt.savefig('results2/flux_vacua.png',dpi=130)
print('saved results2/flux_vacua.png')
