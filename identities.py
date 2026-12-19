"""Deterministic checks of the statements in pmr_extensions_v15 on small random Hamiltonians.
(a) cut rule and segmented trace; (b) layered exponential = sum over all cuts; (c) thermal estimator bound;
(d) off-diagonal tagged-hop estimator: exactness and bound; (e) exactness of the diagonal estimator."""
import numpy as np, itertools, json, math, os
from scipy.linalg import expm
rng=np.random.default_rng(15)
def dde(y):                       # divided difference of exp over nodes y
    n=len(y); return expm(np.diag(np.array(y,complex))+np.diag(np.ones(n-1),1))[0,-1]
def block_ref(H,As,Om,beta):      # int over gaps of Tr[A_M e^{-s_M(H-i Om_M)} ... A_1 e^{-s_1(H-i Om_1)}]
    N=len(H);M=len(As);K=np.zeros((N*M,)*2,complex)
    for i in range(M):
        r=M-1-i;K[i*N:(i+1)*N,i*N:(i+1)*N]=-beta*(H-1j*Om[r]*np.eye(N))
        if i<M-1:K[i*N:(i+1)*N,(i+1)*N:(i+2)*N]=beta*As[r-1]
    return np.trace(As[M-1]@expm(K)[:N,-N:])
def layered(E,vals,Om,beta):      # corner of the layered exponential; vals[r][k], r=0..M-2
    q=len(E)-1;M=len(Om);n=q+1;K=np.zeros((M*n,)*2,complex)
    for r in range(M):
        for k in range(n):
            K[r*n+k,r*n+k]=-beta*(E[k]-1j*Om[r])
            if k<q:K[r*n+k,r*n+k+1]=1
            if r<M-1:K[r*n+k,(r+1)*n+k]=beta*vals[r][k]
    return expm(K)[0,-1]
out={}
# two-level Hamiltonian, one off-diagonal term; all closed words have even length
beta=.8;H=np.array([[.2,-.45],[-.45,.9]]);E2=H.diagonal();g=.45
# (b),(c),(e) diagonal insertions, M=3, general frequencies
As=[np.diag(rng.normal(size=2)) for _ in range(3)];Om=[.7,-1.9,.4]
ref=block_ref(H,As,Om,beta);tot=0;dev=0;ratio=0;vol=0
for q in range(0,17,2):
    for z in (0,1):
        path=[(z+k)%2 for k in range(q+1)];E=[E2[p] for p in path]
        vals=[[As[r][p,p] for p in path] for r in range(2)]
        L=layered(E,vals,Om,beta)
        if q<=6:
            S=sum(vals[0][c1]*vals[1][c2]*beta**2*dde([-beta*(x-1j*Om[0]) for x in E[:c1+1]]+[-beta*(x-1j*Om[1]) for x in E[c1:c2+1]]+[-beta*(x-1j*Om[2]) for x in E[c2:]]) for c1 in range(q+1) for c2 in range(c1,q+1))
            dev=max(dev,abs(S-L)/abs(S))
        w=dde([-beta*x for x in E]).real
        one=layered(E,[[1]*(q+1)]*2,[0,0,0],beta).real;vol=max(vol,abs(one/w-beta**2/2)) if q<=8 else vol
        ratio=max(ratio,abs(L/w)/(beta**2/2*np.prod([abs(a).max() for a in As[:2]])))
        tot+=(beta*g)**q*L*As[2][z,z]
out['layered_vs_cut_sum_rel']=dev;out['volume_identity_abs']=vol;out['max_ratio_to_bound']=ratio;out['diagonal_estimator_vs_exact_abs']=abs(tot-ref)
# (d) off-diagonal insertions A_r = diag(a_r) X, all M integrated over the circle
As=[np.diag(rng.normal(size=2))@np.array([[0,1],[1,0]]) for _ in range(2)]+[np.diag(rng.normal(size=2))]
As=As[:2];Om=[.6,-.3];ref=block_ref(H,As,Om,beta);tot=0;rb=0
for q in range(2,17,2):
    for z in (0,1):
        path=[(z+k)%2 for k in range(q+1)];w=dde([-beta*E2[p] for p in path]).real;W=(beta*g)**q*w;est=0;cnt=0
        for h1,h2 in itertools.permutations(range(1,q+1),2):     # hop h1 is insertion 1, h2 insertion 2, cyclic order is automatic for M=2
            a=As[0][path[h1],path[h1-1]]*As[1][path[h2],path[h2-1]]/g**2
            # after insertion 1 comes gap 2, after insertion 2 comes gap 1 (gap r precedes insertion r)
            lab=lambda k:(Om[1] if h1<=k<h2 else Om[0]) if h1<h2 else (Om[0] if h2<=k<h1 else Om[1])
            est+=a*dde([-beta*(E2[p]-1j*lab(k)) for k,p in enumerate(path)])/w/beta;cnt+=1
        mx=np.prod([abs(a).max() for a in As])/g**2
        rb=max(rb,abs(est)/(cnt/beta*mx));tot+=W*est
out['tagged_hop_estimator_vs_exact_abs']=abs(tot-ref);out['tagged_hop_ratio_to_bound']=rb
# (a) cut rule: A=B=X in H=-gX
X=np.array([[0,1.],[1,0]]);g=.6;s=[.3,.5];ex=np.trace(X@expm(s[1]*g*X)@X@expm(s[0]*g*X));t=0
for q in range(2,30,2):
    for k1 in range(0,q-1): t+=2*(g*s[0])**k1/math.factorial(k1)*(g*s[1])**(q-2-k1)/math.factorial(q-2-k1)
out['cut_rule_abs']=abs(t-ex)

# (f) odd number of off-diagonal insertions (sign (-1)^M), three-state cyclic Hamiltonian, M=3
beta=.35;E3=np.array([.1,.8,.5]);a1=rng.normal(size=3)+1j*rng.normal(size=3);a1*=.5      # a_1(z): amplitude z->z+1
H=np.diag(E3).astype(complex)
for z in range(3):H[(z+1)%3,z]=a1[z];H[z,(z+1)%3]=np.conj(a1[z])
at=lambda z,d:a1[z] if d==1 else np.conj(a1[(z-1)%3])
tl=[rng.normal(size=3)+1j*rng.normal(size=3) for _ in range(3)]          # A_r: z->z+1 with amplitude tl[r][z]
As=[np.array([[tl[r][z] if y==(z+1)%3 else 0 for z in range(3)] for y in range(3)]) for r in range(3)]
Om=[.6,-.3,1.1];ref=block_ref(H,As,Om,beta);tot=0;rb=0
for q in range(3,11):
    for steps in itertools.product((1,-1),repeat=q):
        if sum(steps)%3:continue
        ups=[k for k in range(q) if steps[k]==1]
        for z in range(3):
            path=[z]
            for d in steps:path.append((path[-1]+d)%3)
            w=dde([-beta*E3[p] for p in path]).real;amp=np.prod([at(path[k],steps[k]) for k in range(q)]);est=0;cnt=0
            for tr in itertools.combinations(ups,3):
                for rot in range(3):                                  # insertion r sits at hop h[r]; cyclic order 1,2,3
                    h=[tr[(r+rot)%3] for r in range(3)];order=sorted(range(3),key=lambda r:h[r])
                    lab=[]
                    for k in range(q+1):
                        nx=[r for r in order if h[r]>=k];lab.append(Om[nx[0] if nx else order[0]])
                    est+=np.prod([tl[r][path[h[r]]]/a1[path[h[r]]] for r in range(3)])*dde([-beta*(E3[p]-1j*l) for p,l in zip(path,lab)])/w*(-1)**3/beta;cnt+=1
            if cnt:rb=max(rb,abs(est)/(cnt/beta*np.prod([max(abs(tl[r]/a1)) for r in range(3)])))
            tot+=amp*(-beta)**q*w*est
out['tagged_hop_M3_vs_exact_rel']=abs(tot-ref)/abs(ref);out['tagged_hop_M3_ratio_to_bound']=rb
print(json.dumps(out,indent=1));json.dump(out,open('results/identities.json','w'),indent=1)
