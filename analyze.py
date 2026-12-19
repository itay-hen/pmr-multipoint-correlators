"""Collect raw_*.txt. Errors: batch standard errors over 16 chains x 10 batches (thermal) or 160 independent batches (direct, linearized ratio)."""
import numpy as np, json, glob
ex=json.load(open('results/exact.json'));ref={}
for N in(8,16,32,64):              # independent event-time reference runs
    d=np.vstack([np.loadtxt(f) for f in sorted(glob.glob(f'results/raw_p_N{N}_s*.txt'))])
    ref[N]=[[d[d[:,1]==f][:,5].mean(),d[d[:,1]==f][:,5].std(ddof=1)/len(d[d[:,1]==f])**.5] for f in range(4)]
json.dump(ref,open('results/event_time_reference.json','w'),indent=1)
FR=['(0,0)','(1,0)','(1,-1)','(2,-1)'];out={'thermal':{},'direct':{}}
for N in (4,6,8,16,32,64):
    d=np.array([np.loadtxt(f) for f in sorted(glob.glob(f'results/raw_[tu]_N{N}_s*.txt'))]);C=len(d);assert C==(32 if N==64 else 16)
    rows=[]
    for f in range(4):
        x=d[d[:,:,1]==f].reshape(C,-1,12);nb=x.shape[1];y=x[:,:,2].ravel();n=len(y)
        chain=x[:,:,2].mean(1);r=dict(freq=FR[f],est=y.mean(),se=y.std(ddof=1)/n**.5,se_chain=chain.std(ddof=1)/C**.5,im=x[:,:,3].mean(),se_im=x[:,:,3].std(ddof=1)/n**.5,
          path=x[:,:,5].mean(),se_path=x[:,:,5].std(ddof=1)/n**.5,var_word=x[:,:,4].mean()-y.mean()**2,var_path=x[:,:,7].mean()-x[:,:,5].mean()**2,max=x[:,:,8].max(),q=x[:,:,9].mean(),sec_word=x[:,:,10].mean(),sec_path=x[:,:,11].mean(),batches=n)
        if str(N) in ex['thermal']:r['exact']=ex['thermal'][str(N)][f][0];r['dev']=(r['est']-r['exact'])/r['se'];r['dev_path']=(r['path']-r['exact'])/r['se_path'];r['dev_im']=r['im']/r['se_im'] if r['se_im'] else 0
        if N in ref:r['ref'],r['ref_se']=ref[N][f];r['dev_ref']=(r['est']-r['ref'])/(r['se']**2+r['ref_se']**2)**.5
        rows.append(r)
    out['thermal'][N]=rows
for N in (4,6,8):
    d=np.vstack([np.loadtxt(f) for f in sorted(glob.glob(f'results/raw_d_N{N}_s*.txt'))]);rows=[]
    for f in range(4):
        x=d[d[:,1]==f];z=x[:,5].mean();R=x[:,2].mean()/z;u=(x[:,2]-R*x[:,5])/z;n=len(u)
        I=x[:,3].mean()/z;ui=(x[:,3]-I*x[:,5])/z
        e=ex['direct'][str(N)][f][0];se=u.std(ddof=1)/n**.5
        rows.append(dict(freq=FR[f],est=R,se=se,exact=e,dev=(R-e)/se,dev_im=I/(ui.std(ddof=1)/n**.5) if f else 0,closed=x[:,7].mean(),batches=n,max=x[:,6].max()))
    out['direct'][N]=rows
json.dump(out,open('results/summary.json','w'),indent=1)
for k in out:
    for N,rows in out[k].items():
        print(k,N,{a:'%.4g'%rows[0][a] for a in('q','sec_word','sec_path','closed') if a in rows[0]})
        for r in rows:print('   ',r['freq'],' '.join(f'{a}={v:.5g}' for a,v in r.items() if isinstance(v,float) and a not in('q','sec_word','sec_path','closed')))
