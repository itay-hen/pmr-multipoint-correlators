"""Independent dense references: block exponential over both operator orderings."""
import numpy as np, json, sys
from scipy.linalg import expm
FR=[(0,0),(1,0),(1,-1),(2,-1)]
def ops(N):
    X=np.array([[0,1.],[1,0]]);Z=np.diag([1.,-1.])
    def s(P,i):
        o=np.eye(1)
        for k in range(N):o=np.kron(o,P if k==i else np.eye(2))
        return o
    return [s(X,i) for i in range(N)],[s(Z,i) for i in range(N)]
def three(H,A1,A2,A3,beta):
    n=len(H);Zp=np.trace(expm(-beta*H)).real;res=[]
    for n1,n2 in FR:
        o1,o2=2*np.pi*n1/beta,2*np.pi*n2/beta;t=0
        for first,second,mid in((A2,A1,o1),(A1,A2,o2)):       # 'first' acts first; gaps: o1+o2, mid, 0
            K=np.zeros((3*n,3*n),complex);
            for i,w in enumerate((0,mid,o1+o2)):K[i*n:(i+1)*n,i*n:(i+1)*n]=-beta*H+1j*beta*w*np.eye(n)
            K[:n,n:2*n]=beta*second;K[n:2*n,2*n:]=beta*first
            t+=np.trace(A3@expm(K)[:n,2*n:])
        res.append([float((t/Zp).real),float((t/Zp).imag)])
    return res
if __name__=='__main__':
    out={'thermal':{},'direct':{}}
    for N in(4,6,8):
        X,Z=ops(N);b=range(N)
        H=-sum(Z[i]@Z[(i+1)%N] for i in b)-.5*sum(Z)-2*sum(X)
        out['thermal'][N]=three(H,Z[0],Z[1],Z[2],2.0)
        H=-sum(Z[i]@Z[(i+1)%N] for i in b)-.5*sum(X[i]@X[(i+1)%N] for i in b)
        out['direct'][N]=three(H,X[0],X[1],X[0]@X[1],.5);print(N,out['thermal'][N],out['direct'][N],flush=True)
    json.dump(out,open('results/exact.json','w'),indent=1)
