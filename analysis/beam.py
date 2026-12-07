"""Spatial apparent fluorescence attenuation. No absolute photometry assumed."""
from pathlib import Path
import csv, json
import numpy as np
from PIL import Image, ImageOps
from scipy.optimize import least_squares
from scipy.stats import t


def read_image(path):
    return np.asarray(ImageOps.exif_transpose(Image.open(path)).convert('RGB'))


def analyze(im, p0, p1, half=25, bins=40, channel='G', linear=True,
            bg=True, offset=65, px_per_cm=None, clip=250, max_clip=.05):
    p0,p1=np.asarray(p0,float),np.asarray(p1,float)
    L=np.linalg.norm(p1-p0)
    if L < bins or half<3 or bins<8 or (bg and offset<=2*half):
        raise ValueError('Choose a longer axis, >=8 bins, half-width >=3 px, and background offset >2 half-widths.')
    if px_per_cm is not None and px_per_cm<=0: raise ValueError('Calibration must be positive.')
    u=(p1-p0)/L; v=np.array([-u[1],u[0]])
    margin=(offset if bg else 0)+half+2
    lo=np.maximum(np.floor(np.minimum(p0,p1)-margin).astype(int),0)
    hi=np.minimum(np.ceil(np.maximum(p0,p1)+margin).astype(int)+1,[im.shape[1],im.shape[0]])
    yy,xx=np.mgrid[lo[1]:hi[1],lo[0]:hi[0]]
    along=(xx-p0[0])*u[0]+(yy-p0[1])*u[1]
    across=(xx-p0[0])*v[0]+(yy-p0[1])*v[1]
    raw=im[lo[1]:hi[1],lo[0]:hi[0]].astype(float)
    a=raw/255
    if linear: a=np.where(a<=.04045,a/12.92,((a+.055)/1.055)**2.4)
    if channel in 'RGB' and len(channel)==1:
        j='RGB'.index(channel); signal=a[...,j]; clipped=raw[...,j]>=clip
    else:
        signal=a @ np.array([.2126,.7152,.0722]); clipped=np.any(raw>=clip,axis=2)
    beam=np.abs(across)<=half
    side=(np.abs(across-offset)<=half)|(np.abs(across+offset)<=half)
    rows=[]
    edges=np.linspace(0,L,bins+1)
    for i in range(bins):
        sel=(along>=edges[i])&(along<edges[i+1]); m=sel&beam; b=sel&side
        n=int(m.sum()); nb=int(b.sum()); f=float(clipped[m].mean()) if n else 1.
        fb=float(clipped[b].mean()) if nb and bg else 0.
        z=signal[m&~clipped]; zb=signal[b&~clipped]
        # Reject heavily clipped bins; surviving-pixel means are descriptive only.
        good=n>0 and len(z)>10 and f<=max_clip and (not bg or (len(zb)>10 and fb<=max_clip))
        s=float(np.mean(z)) if len(z) else np.nan
        base=float(np.mean(zb)) if bg and len(zb) else (np.nan if bg else 0.)
        # Variability of longitudinal sub-block means; not camera repeatability.
        vals=[]
        for j in range(4):
            low=edges[i]+(edges[i+1]-edges[i])*j/4; high=edges[i]+(edges[i+1]-edges[i])*(j+1)/4
            sub=(along>=low)&(along<high); aa=signal[m&sub&~clipped]; bb=signal[b&sub&~clipped]
            if len(aa)>3 and (not bg or len(bb)>3): vals.append(aa.mean()-(bb.mean() if bg else 0))
        spread=float(np.std(vals,ddof=1)/np.sqrt(len(vals))) if len(vals)>1 else np.nan
        center=(edges[i]+edges[i+1])/2
        rows.append(dict(x_px=center,x_cm=center/px_per_cm if px_per_cm else np.nan,beam=s,background=base,signal=s-base,spatial_se_proxy=spread,clipped_fraction=f,bg_clipped_fraction=fb,n_pixels=n,valid=good))
    return rows, L


def fit_profile(rows, calibrated=False):
    x=np.array([r['x_cm' if calibrated else 'x_px'] for r in rows]); y=np.array([r['signal'] for r in rows]); ok=np.array([r['valid'] for r in rows])&np.isfinite(x)&np.isfinite(y)
    if ok.sum()<8: raise ValueError('Fewer than 8 usable bins after clipping/background filtering.')
    a,b=x[ok],y[ok]; scale=float(np.ptp(a)); start=float(a.min()); z=(a-start)/scale
    # A is extrapolated to first retained bin, not to physical cuvette entrance.
    model=lambda p, z: p[0]*np.exp(-p[1]*z)+p[2]
    amp=max(float(np.ptp(b)),1e-8); base=float(np.median(b[-3:]))
    fits=[least_squares(lambda p:model(p,z)-b,[amp,k,base],bounds=([0,0,-np.inf],[np.inf,100,np.inf]),x_scale='jac',max_nfev=4000) for k in [.1,1,4,15]]
    f=min(fits,key=lambda a:np.dot(a.fun,a.fun)); A,k,B=f.x; mu=k/scale
    rss=float(np.dot(f.fun,f.fun)); dof=len(b)-3; tss=float(np.sum((b-b.mean())**2))
    sv=np.linalg.svd(f.jac,compute_uv=False); cond=float(sv[0]/sv[-1]) if sv[-1]>0 else np.inf
    identifiable=(np.linalg.matrix_rank(f.jac)==3 and cond<1e6 and k>1e-5 and k<99.9 and A>1e-8 and f.success)
    se=float(np.sqrt(np.diag(np.linalg.pinv(f.jac.T@f.jac)*rss/dof))[1]/scale) if identifiable else np.nan
    pred=model(f.x,(x-start)/scale)
    return dict(A=float(A),B=float(B),mu=float(mu),mu_conditional_se=se,mu_ci95_halfwidth=float(t.ppf(.975,dof)*se),unit='cm^-1' if calibrated else 'px^-1',reference_x=start,R2=1-rss/tss if tss>0 else np.nan,rmse=float(np.sqrt(rss/len(b))),n_valid=int(ok.sum()),jac_condition=cond,identifiable=bool(identifiable),pred=pred,ok=ok,x=x,y=y)


def overlay(ax,im,p0,p1,half,bg,offset):
    from matplotlib.patches import Polygon
    ax.clear(); ax.imshow(im); p0,p1=np.asarray(p0),np.asarray(p1); u=p1-p0; u=u/np.linalg.norm(u); v=np.array([-u[1],u[0]])
    for d,col in [(0,'yellow')]+([(-offset,'cyan'),(offset,'cyan')] if bg else []):
        ax.add_patch(Polygon([p0+v*(d-half),p1+v*(d-half),p1+v*(d+half),p0+v*(d+half)],closed=True,fill=False,edgecolor=col,linewidth=1.3))
    ax.annotate('',xy=p1,xytext=p0,arrowprops={'arrowstyle':'->','color':'white','lw':1.3}); ax.set_axis_off(); ax.set_title('Beam ROI (yellow); background strips (cyan)')


def plots(ax,res,rows):
    a,b=ax; a.clear(); b.clear(); x=res['x']; y=res['y']; ok=res['ok']; pred=res['pred']; e=np.array([r['spatial_se_proxy'] for r in rows]); e=np.where(np.isfinite(e),e,0)
    a.errorbar(x[ok],y[ok],yerr=e[ok],fmt='o',ms=3,label='Usable bins; spatial SE proxy'); a.scatter(x[~ok],y[~ok],marker='x',label='Excluded bins')
    a.plot(x[ok],pred[ok],label='Exponential + offset'); a.legend(fontsize=8); a.set_ylabel('Camera signal (relative units)'); a.grid(alpha=.2)
    a.set_title(f"Apparent attenuation = {res['mu']:.3g} {res['unit']}; R² = {res['R2']:.3f}"+(' [poorly identified]' if not res['identifiable'] else ''))
    b.scatter(x[ok],(y-pred)[ok],s=10); b.axhline(0,ls='--',c='gray'); b.set_ylabel('Residual'); b.set_xlabel('Distance along ROI [cm]' if res['unit']=='cm^-1' else 'Distance along ROI [pixel]'); b.grid(alpha=.2); b.set_xlim(a.get_xlim())


def save_profile_only(folder,rows,settings):
    folder=Path(folder); folder.mkdir(parents=True,exist_ok=True)
    with (folder/'profile.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    (folder/'fit.json').write_text(json.dumps(dict(settings=settings,fit=None),indent=2))


def save_results(folder,rows,res,settings):
    folder=Path(folder); folder.mkdir(parents=True,exist_ok=True)
    with (folder/'profile.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])+['fit','residual']); w.writeheader()
        for i,r in enumerate(rows): w.writerow(dict(r,fit=res['pred'][i],residual=res['y'][i]-res['pred'][i]))
    def clean(obj):
        if isinstance(obj,dict): return {k:clean(v) for k,v in obj.items()}
        if isinstance(obj,(float,np.floating)) and not np.isfinite(obj): return None
        return obj
    (folder/'fit.json').write_text(json.dumps(clean(dict(settings=settings,fit={k:v for k,v in res.items() if k not in ('pred','ok','x','y')})),indent=2,allow_nan=False))
