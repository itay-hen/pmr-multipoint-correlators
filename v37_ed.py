"""Three sites. Check order and both zero-frequency estimators."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os
import numpy as np
from scipy.linalg import expm
import sys
import subprocess
import tempfile
lib=Path(sys.argv[1]).resolve()
root=Path(__file__).resolve().parent
b,j,h,g=.9,.4,.35,.85
x=np.arange(8)
z=1-2*((x[:,None]>>np.arange(3))&1)
e=-j*(z*np.roll(z,1,axis=1)).sum(1)-h*z.sum(1)
H=np.diag(e)
for k in range(3):
    H[x,x^(1<<k)]=-g
energies,u=np.linalg.eigh(H)
rho=(u*np.exp(-b*energies))@u.T
q=-b*np.trace((H-np.diag(e))@rho)/np.trace(rho)
# Sum both time orderings of the two integrated insertions.
def corner(i,j):
    a=np.kron(np.eye(3),-b*H)
    a[:8,8:16]=b*np.diag(z[:,i])
    a[8:16,16:]=b*np.diag(z[:,j])
    return np.diag(expm(a)[:8,16:])@z[:,2]/np.trace(rho)
moment=corner(0,1)+corner(1,0)
target=np.array([q,moment,moment])
with tempfile.TemporaryDirectory() as out:
    folder=Path(out)
    subprocess.run([os.getenv('CC','cc'),'-O2','-std=gnu11','-DPMR_V37','-c',root/'manyspin.c',
                    '-o',folder/'host.o'],check=True)
    subprocess.run([os.getenv('CXX','c++'),'-O2','-std=c++17','-I',lib,folder/'host.o',
                    root/'v37_worldline.cpp',lib/'closed_proposal.cpp','-o',folder/'run'],check=True)
    def sample(seed):
        args=[folder/'run','thermal','3',str(b),str(j),str(h),str(g),'30','400','1',str(seed)]
        r=subprocess.run(args,capture_output=True,text=True,check=True)
        assert int(r.stderr.split('v37 changes ')[1])>0
        return np.fromstring(r.stdout,sep=' ').reshape(-1,4,12)[:,0,[9,2,5]].mean(0)
    with ThreadPoolExecutor(4) as pool:
        a=np.array(list(pool.map(sample,range(400,412))))
    se=a.std(0,ddof=1)/np.sqrt(len(a))
    print('q, word and path means',a.mean(0),'ED',target,'SE',se)
    assert np.all(se>0) and np.all(abs(a.mean(0)-target)<6*se)
