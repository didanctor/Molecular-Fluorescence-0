import zipfile, io, numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.special import expit
from pathlib import Path
root=Path(__file__).resolve().parent
archive=root.parent/'BeamFluorescenceLab.zip'
def pure(x,p): a,k,b=p;return a*np.exp(-k*x)+b
def entrance(x,p): a,k,x0,w,b=p;return a*np.exp(-k*x)*expit((x-x0)/w)+b
models={'Exponential':(pure,3),'Entrance × exponential':(entrance,5)}
fig,ax=plt.subplots(2,2,figsize=(11,6.7),layout='constrained',sharex='col'); rows=[]
with zipfile.ZipFile(archive) as z:
 for j,(i,c) in enumerate([(27,.1),(29,.025)]):
  d=pd.read_csv(io.BytesIO(z.read(f'BeamFluorescenceLab/demo{i}/photo_{i}/profile.csv'))); ok=d.valid & d.signal.notna(); x=d.x_px[ok].to_numpy(); y=d.signal[ok].to_numpy(); u=d.spatial_se_proxy[ok].to_numpy(); x0=x.min(); L=np.ptp(x); t=(x-x0)/L;n=len(y);a,b=ax[:,j];a.errorbar(x,y,yerr=u,fmt='o',ms=3,label='Retained data (spatial SE proxy)'); a.scatter(d.x_px[~ok],d.signal[~ok],marker='x',label='Excluded'); xx=np.linspace(x.min(),x.max(),500); tt=(xx-x0)/L
  for name,(fn,k) in models.items():
   if k==3: starts=[[max(np.ptp(y),.001),r,0] for r in [.1,1,4,12]];bounds=([0,0,-np.inf],[np.inf,100,np.inf])
   else: starts=[[max(np.ptp(y),.001),r,h,w,0] for r in [.2,2,6,15] for h in [-.3,0,.15,.3] for w in [.025,.1,.3]];bounds=([0,0,-1,.005,-np.inf],[10000,100,1,2,np.inf])
   fits=[least_squares(lambda p:fn(t,p)-y,p0,bounds=bounds,x_scale='jac',max_nfev=2000) for p0 in starts]; f=min(fits,key=lambda z:np.dot(z.fun,z.fun));res=y-fn(t,f.x);rss=res@res; R2=1-rss/np.sum((y-y.mean())**2);K=k+1; aicc=n*np.log(rss/n)+2*K+2*K*(K+1)/(n-K-1); sign=np.sign(res); runs=1+np.sum(sign[1:]!=sign[:-1]); sv=np.linalg.svd(f.jac,compute_uv=False);cond=sv[0]/sv[-1] if sv[-1]>0 else np.inf
   line=a.plot(xx,fn(tt,f.x),label=f'{name} (R²={R2:.3f})')[0]; b.plot(x,res,'o-',ms=3,lw=.7,color=line.get_color(),label=name); rows.append(dict(photo=i,C_mM=c,model=name,n=n,R2=R2,RMSE=np.sqrt(rss/n),AICc_iid=aicc,runs=runs,mu_px_inv=f.x[1]/L,jac_condition=cond,params=str(f.x)))
  a.set(title=f'Fluorescein, {c:g} mM — photo {i}',ylabel='Camera signal (relative units)');a.legend(fontsize=8);b.axhline(0,color='gray',ls='--');b.set(xlabel='Distance along ROI [pixel]',ylabel='Residual');a.grid(alpha=.2);b.grid(alpha=.2)
fig.savefig(root/'demo_comparison.png',dpi=170);pd.DataFrame(rows).to_csv(root/'results.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
