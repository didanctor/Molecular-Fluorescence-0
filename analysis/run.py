import argparse,io,zipfile,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from PIL import Image,ImageOps
from scipy.optimize import least_squares
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from beam import analyze,overlay
ROOT=Path(__file__).resolve().parent
COL={'green':'#15803d','blue':'#2563eb','white':'#555555','unidentified':'#6b7280'}
MOD={'Exponential':'#d97706','Entrance x exponential':'#16805a'}
def model(t,p):
    return p[0]*np.exp(-p[1]*t)+p[-1] if len(p)==3 else p[0]*np.exp(-p[1]*t)*expit((t-p[2])/p[3])+p[-1]
def fit(x,y,k):
    L=np.ptp(x);t=(x-x.min())/L;a=max(np.ptp(y),1e-4);b=np.median(y[-3:]);n=len(y)
    if k==3: starts=[[a,r,b] for r in [.1,1,4,12]];bounds=([0,0,-np.inf],[np.inf,100,np.inf])
    else: starts=[[a,r,h,w,b] for r in [.3,3,12] for h in [-.2,.15,.4] for w in [.04,.2]];bounds=([0,0,-1,.005,-np.inf],[10000,100,1,2,np.inf])
    fs=[least_squares(lambda p:model(t,p)-y,p,bounds=bounds,x_scale='jac',max_nfev=600) for p in starts];f=min(fs,key=lambda z:z.fun@z.fun);p=f.x;res=y-model(t,p);rss=res@res;tss=np.sum((y-y.mean())**2);K=k+1
    sv=np.linalg.svd(f.jac,compute_uv=False);cond=sv[0]/sv[-1] if sv[-1]>0 else np.inf
    boundary=p[1]<1e-5 or p[1]>99.9 or p[0]<1e-8 or (k==5 and (p[2]<-.999 or p[2]>.999 or p[3]<.0051 or p[3]>1.999 or p[0]>9999))
    se=np.sqrt(max(0,np.linalg.pinv(f.jac.T@f.jac,rcond=1e-14)[1,1]*rss/(n-k)))/L
    identifiable=bool(f.success and cond<1e6 and not boundary and np.isfinite(se) and se<p[1]/L)
    s=np.sign(res[res!=0]);runs=int(1+np.sum(s[1:]!=s[:-1])) if len(s) else 0
    return dict(p=p,ref=x.min(),scale=L,R2=1-rss/tss if tss>0 else np.nan,RMSE=np.sqrt(rss/n),AICc_iid=n*np.log(max(rss/n,1e-300))+2*K+2*K*(K+1)/(n-K-1) if n>K+1 else np.nan,mu_px_inv=p[1]/L,mu_conditional_se=se if identifiable else np.nan,jac_condition=cond,identifiable=identifiable,boundary=bool(boundary),success=bool(f.success),runs=runs)
def image_from(z,r):
    name=next(n for n in z.namelist() if n.endswith('/'+r['source_filename']) or n==r['source_filename']);return np.asarray(ImageOps.exif_transpose(Image.open(io.BytesIO(z.read(name)))).convert('RGB'))
def process(task):
    path,r=task
    with zipfile.ZipFile(path) as z:im=image_from(z,r)
    p0=[r['roi_x_start_px'],r['roi_y_start_px']];p1=[r['roi_x_end_px'],r['roi_y_end_px']]
    rows,_=analyze(im,p0,p1,half=r['roi_half_height_px'],bins=40,channel='G',linear=True,bg=True,offset=65,clip=250,max_clip=.05)
    d=pd.DataFrame(rows);ok=d.valid & d.signal.notna();x=d.x_px[ok].to_numpy();y=d.signal[ok].to_numpy();fits={}
    if len(y)>=8 and np.ptp(y)>1e-10:
        for name,k in zip(MOD,[3,5]):
            try:fits[name]=fit(x,y,k)
            except Exception as e:print(r['photo_id'],name,repr(e),flush=True)
    print(r['photo_id'],len(y),[(n,round(f['R2'],4)) for n,f in fits.items()],flush=True)
    return r,d,fits

def draw(a,b,r,d,fits,small=False):
    ok=d.valid & d.signal.notna();x=d.x_px[ok].to_numpy();y=d.signal[ok].to_numpy();err=d.spatial_se_proxy[ok].to_numpy()
    a.errorbar(x,y,yerr=err,fmt='o',color='#2563eb',ms=2.6 if small else 3.5,elinewidth=.7,alpha=.9,label='Retained bins; spatial SE proxy');a.scatter(d.x_px[~ok],d.signal[~ok],marker='x',color='#a1a1aa',s=11,label='Excluded (if finite)')
    for v in d.x_px[~ok]:a.axvline(v,color='#b91c1c',alpha=.09,lw=2)
    if len(x):
        xx=np.linspace(x.min(),x.max(),400)
        for name,f in fits.items():
            pred=model((x-f['ref'])/f['scale'],f['p']);a.plot(xx,model((xx-f['ref'])/f['scale'],f['p']),color=MOD[name],lw=1.5,label=f"{name} (R²={f['R2']:.3f})");b.plot(x,y-pred,'o-',color=MOD[name],ms=2.6,lw=.75,label=name)
    c=r['nominal_concentration_mM'];title=f"Photo {r['photo_id']} | "+(f"{c:g} mM" if pd.notna(c) else 'concentration unknown')+f" | {ok.sum()}/40 bins"
    if not fits:title+=' | no fit'
    a.set_title(title,fontsize=10 if small else 12);a.set_ylabel('Camera signal');b.set_ylabel('Residual');b.set_xlabel('Distance along ROI [px]');b.axhline(0,color='0.4',ls='--',lw=.8);a.set_xlim(0,d.x_px.iloc[-1]+(d.x_px.iloc[1]-d.x_px.iloc[0])/2)
    for ax in [a,b]:ax.grid(alpha=.17);ax.tick_params(labelsize=8)
    if fits:a.legend(fontsize=6.5 if small else 8,loc='best')

def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--workers',type=int,default=4);args=p.parse_args()
    index=pd.read_csv(ROOT/'photo_index.csv');index['order']=index.excitation.map({k:i for i,k in enumerate(COL)});index=index.sort_values(['order','sample_number']);rr=index.to_dict('records')
    with ProcessPoolExecutor(max_workers=args.workers) as ex:output=list(ex.map(process,[(args.archive,r) for r in rr]))
    summary=[];profiles=[]
    with zipfile.ZipFile(args.archive) as z,PdfPages(ROOT/'all_photos.pdf') as allpdf:
        for group in COL:
            batch=[v for v in output if v[0]['excitation']==group];folder=ROOT/group;folder.mkdir(exist_ok=True)
            with PdfPages(ROOT/f'{group}.pdf') as pdf:
                for r,d,fs in batch:
                    i=r['photo_id'];im=image_from(z,r);fig=plt.figure(figsize=(9,8.2),layout='constrained');gs=fig.add_gridspec(3,1,height_ratios=[1.65,1,.75]);ax=fig.add_subplot(gs[0]);a=fig.add_subplot(gs[1]);b=fig.add_subplot(gs[2],sharex=a)
                    overlay(ax,im,[r['roi_x_start_px'],r['roi_y_start_px']],[r['roi_x_end_px'],r['roi_y_end_px']],r['roi_half_height_px'],True,65)
                    fig.suptitle(f'{group.upper()} excitation | photo {i}'+(' | order-inferred concentration' if group=='green' else ''),color=COL[group],fontweight='bold');draw(a,b,r,d,fs)
                    pdf.savefig(fig);allpdf.savefig(fig);fig.savefig(folder/f'photo_{i}.png',dpi=120);plt.close(fig)
                    ok=d.valid & d.signal.notna();base=dict(photo_id=i,excitation=group,C_mM=r['nominal_concentration_mM'],mapping_basis=r['mapping_basis'],n_valid=int(ok.sum()),n_rejected=40-int(ok.sum()),max_clip_fraction=float(d.clipped_fraction.max()))
                    for name in MOD:
                        if name not in fs:summary.append(dict(base,model=name,status='not fitted'));continue
                        f=fs[name];summary.append(dict(base,model=name,status='fit',**{k:v for k,v in f.items() if k!='p'},parameters=json.dumps(f['p'].tolist())))
                        d[name+'_pred']=np.where(ok,model((d.x_px-f['ref'])/f['scale'],f['p']),np.nan);d[name+'_residual']=d.signal-d[name+'_pred']
                    d.insert(0,'photo_id',i);d.insert(1,'excitation',group);d.insert(2,'C_mM',r['nominal_concentration_mM']);profiles.append(d)
            for part in range((len(batch)+4)//5):
                sub=batch[part*5:(part+1)*5];fig,axs=plt.subplots(len(sub),2,figsize=(11,2.55*len(sub)),layout='constrained',squeeze=False,gridspec_kw={'width_ratios':[1.2,1]})
                for (r,d,fs),(a,b) in zip(sub,axs):draw(a,b,r,d,fs,True)
                fig.suptitle(f'{group.upper()} excitation — fits and residuals ({part+1}/{(len(batch)+4)//5})',fontsize=15,fontweight='bold',color=COL[group]);fig.savefig(ROOT/f'{group}_overview_{part+1}.png',dpi=130);plt.close(fig)
    pd.DataFrame(summary).to_csv(ROOT/'results.csv',index=False);pd.concat(profiles,ignore_index=True).to_csv(ROOT/'profiles.csv',index=False)
if __name__=='__main__':main()
