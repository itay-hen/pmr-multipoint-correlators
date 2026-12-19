# New runs preserve the recorded results beside this script.
from pathlib import Path as _R3Path
from datetime import datetime as _R3Date
import uuid as _R3UUID
_R3OUT = _R3Path(__file__).resolve().parent / "rerun_outputs" / (_R3Date.now().strftime("%Y%m%d_%H%M%S")+"_"+_R3UUID.uuid4().hex[:8])
_R3OUT.mkdir(parents=True, exist_ok=False)
print("New verification outputs:", _R3OUT, flush=True)
import numpy as np,math,json,itertools
from scipy.linalg import expm
from functools import lru_cache
rng=np.random.default_rng(781711);N=2;M=3;beta=.6
H=np.array([[.2,.35+.1j],[.35-.1j,.8]],complex);A=[np.array([[.3,1j],[-1j,-.1]]),np.array([[1,.2],[.2,-.5]]),np.array([[.1,.3+.2j],[.3-.2j,.7]])];b=abs(H[1,0]);E=H.diagonal().real
out=[]
for om in [[0,0,0],[0,2*np.pi/beta,-2*np.pi/beta],[0,.7,1.3]]:
 K=np.zeros((N*M,N*M),complex)
 for r in range(M):K[r*N:(r+1)*N,r*N:(r+1)*N]=-beta*H+1j*beta*om[M-1-r]*np.eye(N)
 for r in range(M-1):K[r*N:(r+1)*N,(r+1)*N:(r+2)*N]=beta*A[M-2-r]
 ref=np.trace(expm(K)[:N,-N:]@A[-1])
 @lru_cache(None)
 def kernel(nodes):
  ns=np.array(nodes);T=np.diag(ns)+np.diag(np.ones(len(ns)-1),1)
  return math.factorial(len(ns)-1)*expm(T)[0,-1]
 constant=N**M*np.exp(beta*b)*beta**(M-1)/math.factorial(M-1)
 # exact truncated path sum: independent of Monte Carlo normalization
 def draw(n):
  vals=np.zeros(n,complex)
  for it in range(n):
   q=int(rng.poisson(beta*b));cuts=sorted(rng.choice(q+M-1,M-1,replace=False));comp=np.diff([-1]+cuts+[q+M-1])-1
   z=int(rng.integers(N));st=z;nodes=[];amp=1+0j
   for r in range(M):
    nodes.append(-beta*E[st]+1j*beta*om[r])
    for _ in range(comp[r]):
     ns=1-st;amp*=H[ns,st]/b;st=ns;nodes.append(-beta*E[st]+1j*beta*om[r])
    ns=int(rng.integers(N)) if r<M-1 else z;amp*=A[r][ns,st];st=ns
   vals[it]=constant*(-1)**q*amp*kernel(tuple(sorted(nodes,key=lambda z:(z.real,z.imag))))
  return vals
 vals=draw(40000);mean=np.mean(vals);se=[np.std(vals.real,ddof=1)/np.sqrt(len(vals)),np.std(vals.imag,ddof=1)/np.sqrt(len(vals))]
 assert abs(mean.real-ref.real)<6*se[0];assert abs(mean.imag-ref.imag)<6*se[1]
 out.append(dict(omega=om,reference=[ref.real,ref.imag],estimate=[mean.real,mean.imag],standard_errors=se,samples=len(vals),kernel_cache=kernel.cache_info()._asdict(),bound=constant*np.prod([np.max(abs(a)) for a in A])))
json.dump(dict(seed=781711,N=N,beta=beta,controls=out,method='IID Poisson/composition/insertion-path sampler; independent block exponential reference; ordinary double precision'),open(str(_R3OUT / 'multipoint_checks.json'),'w'),indent=2)
print('three three-point merged-kernel Monte Carlo controls passed')
