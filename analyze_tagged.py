"""Tagged-hop runs against dense references; prints the LaTeX rows."""
import numpy as np, json, glob
from exact import ops,three
X8={};out={}
for N in(4,6,8):
    X,Z=ops(N);b=range(N);H=-sum(Z[i]@Z[(i+1)%N] for i in b)-.5*sum(Z)-2*sum(X)
    X8[N]=[three(H,*A,2.0) for A in((X[0],X[1],X[2]),(Z[0],X[1],Z[2]),(X[0],X[0],X[1]))]
json.dump(X8,open('results/exact_tagged.json','w'),indent=1)
B=4.;bound=[.25*(B*B+B)**3/64,4*(B*B+B)/4,.25*(B**4+4*B**3+2*B**2)*(B*B+B)/64]
for N in(4,6,8,16,32,64):
    d=np.stack([np.loadtxt(f) for f in sorted(glob.glob(f'results/raw_g_N{N}_s*.txt'))]);out[N]=[]
    for k in range(3):
        for f in range(4):
            # Average successive batches within each independent seed first.
            runs=np.stack([run[(run[:,1]==k)&(run[:,2]==f)] for run in d])
            if len(runs)<2:
                raise ValueError("Need at least two independent chains")
            e,ei=runs[:,:,3:5].mean(axis=1).std(axis=0,ddof=1)/np.sqrt(len(runs))
            x=runs.reshape(-1,runs.shape[-1])
            n=len(x)
            r=dict(case=k,freq=f,n=n,est=x[:,3].mean(),se=e,im_dev=x[:,4].mean()/ei if f else 0,second=x[:,5].mean(),bound=bound[k])
            if N in X8:r['exact']=X8[N][k][f][0];r['dev']=(r['est']-r['exact'])/e
            out[N].append(r);print(N,k,f,' '.join(f'{a}={v:.5g}' for a,v in r.items() if a not in('case','freq')))
json.dump(out,open('results/summary_tagged.json','w'),indent=1)
