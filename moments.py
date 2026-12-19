"""Walk-by-walk check of the count-moment bound (Theorem thm:moment) on a complex three-state Hamiltonian with signed weights."""
import numpy as np, json, itertools
from math import comb, factorial
from scipy.linalg import expm
rng=np.random.default_rng(16);beta=.6;n=3
D0=rng.normal(size=n);c=rng.normal(size=n)+1j*rng.normal(size=n)
# P_1|z>=|z+1>, P_2|z>=|z-1>; amplitude of hop from z to y is D_j(y)
D={1:np.array([c[(y-1)%n] for y in range(n)]),2:np.array([np.conj(c[y]) for y in range(n)])}
H=np.diag(D0).astype(complex)
for z in range(n):H[(z+1)%n,z]+=D[1][(z+1)%n];H[(z-1)%n,z]+=D[2][(z-1)%n]
assert np.allclose(H,H.conj().T)
Ht=np.diag(D0)-abs(H-np.diag(np.diag(H)))           # stoquastic comparison matrix
QM=13
def dd(E):                                         # e^{-beta[E]}
    q=len(E)-1;return expm(-beta*(np.diag(E)+np.diag(np.ones(q),1)))[0,q]
cache={};S=0;Z=0;mom={}
K=[(k,l) for k in range(5) for l in range(5) if 0<k+l<=4]
ff=lambda a,k:np.prod([a-i for i in range(k)]) if k else 1
for q in range(QM+1):
    for n1 in range(q+1):
        if (n1-(q-n1))%n:continue
        for pos in itertools.combinations(range(q),n1):
            js=[2]*q
            for p in pos:js[p]=1
            for z0 in range(n):
                z=z0;a=1;E=[D0[z]]
                for j in js:z=(z+(1 if j==1 else -1))%n;a*=D[j][z];E.append(D0[z])
                key=tuple(sorted(E))
                if key not in cache:cache[key]=dd(key)
                w=a*cache[key];Z+=w;S+=abs(w)
                for k,l in K:mom[k,l]=mom.get((k,l),0)+abs(w)*ff(n1,k)*ff(q-n1,l)
b1,b2=beta*max(abs(D[1])),beta*max(abs(D[2]))
out=dict(q_max=QM,Z_rel=float(abs(Z/np.trace(expm(-beta*H))-1)),absW_rel=float(abs(S/np.trace(expm(-beta*Ht))-1)),
 mean_sign=float(abs(Z)/S),max_ratio_to_bound=float(max(mom[k]/S/(b1**k[0]*b2**k[1]) for k in K)),
 ratios={str(k):float(mom[k]/S/(b1**k[0]*b2**k[1])) for k in K},
 falling_identity=all(ff(a,m)**2==sum(comb(m,i)**2*factorial(i)*ff(a,2*m-i) for i in range(m+1)) for a in range(12) for m in range(1,5)))
json.dump(out,open('results/moments.json','w'),indent=1);print(out)
