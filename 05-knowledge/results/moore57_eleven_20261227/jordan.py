"""One-sided integer certificates for the five-site Moore wave test.

The LP proposes an integral separating functional. No optimizer status or
floating-point tolerance is a reason to reject a candidate.
"""
from itertools import combinations, product
from math import comb
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

EXCEPTIONS = [
    (0, 12, 24, 36, 84),
    (0, 12, 24, 50, 86),
    (0, 12, 25, 48, 75),
    (0, 12, 29, 36, 115),
    (0, 12, 29, 58, 75),
    (0, 16, 32, 37, 53),
    (0, 16, 32, 37, 58),
    (0, 16, 32, 37, 74),
    (0, 16, 32, 37, 79),
    (0, 16, 32, 53, 58),
    (0, 16, 32, 53, 79),
]

def waves():
    out = []
    for x,y in product(range(11), repeat=2):
        a = [x,y]
        for _ in range(3):
            a.append((3*a[-1]-a[-2]) % 11)
        if (3*a[4]-a[3])%11 != x or (3*x-a[4])%11 != y:
            raise ValueError(a)
        out.append(a)
    return np.array(out, dtype=np.int64)

W = waves()
TRANSFORMS = np.array([((11*((s*W[:,i])%11))+(s*W[:,(i+d)%5])%11)
                       for s in range(1,11) for i in range(5) for d in (1,-1)])
DIFF = ((W[:,None,:2]-W[None,:,:2])%11) @ np.array([11,1])

def representatives(k):
    # One distinguished wave is zero. All others are interchangeable.
    # Only for equal weights may we re-center at every wave.
    q = k-1
    number = np.array([[comb(i-1,j) if i else 0 for i in range(121)]
                       for j in range(1,q+1)],dtype=np.int64)
    seen = np.zeros(comb(120,q),dtype=bool)
    for ix in combinations(range(1,121),q):
        code = sum(number[j,x] for j,x in enumerate(ix))
        if seen[code]:
            continue
        U = np.array((0,)+ix)
        O = DIFF[U[:,None],U[None,:]] if k==5 else U[None,:]
        # Recenter, then rotate/reflect the five sites and scale all waves.
        I = np.sort(TRANSFORMS[:,O].reshape(-1,k),axis=1)[:,1:]
        seen[number[np.arange(q),I].sum(axis=1)]=True
        yield U
    if not seen.all():
        raise AssertionError('incomplete orbit cover')

def moments(m):
    k = len(m)
    v = np.array(list(product(range(k), repeat=5)),dtype=np.int64)
    features=[np.ones(len(v),dtype=np.int64)]
    y=[25]
    for i in range(5):
        for a in range(1,k):
            features.append(v[:,i]==a)
            y.append(5*m[a])
    for i,j in combinations(range(5),2):
        for a,b in product(range(1,k),repeat=2):
            features.append((v[:,i]==a)&(v[:,j]==b))
            y.append(m[a]*m[b])
    return v,csr_matrix(np.column_stack(features)),np.array(y,dtype=np.int64)

def separate(N,y):
    # Display the exact separator test independently of LP convergence.
    r=linprog(-y,A_ub=N,b_ub=np.zeros(N.shape[0]),bounds=(-1,1),method='highs')
    if r.x is None or not np.all(np.isfinite(r.x)) or np.max(abs(r.x))>2:
        return False
    z=np.rint(1000000*r.x).astype(np.int64)
    z[0]-=(N@z).max()
    return (N@z).max()<=0 and y@z>0

def run(m):
    v,M,y=moments(m)
    reps=certified=0
    exceptions=[]
    for U in representatives(len(m)):
        reps+=1
        N=M[W[U][v,np.arange(5)].sum(axis=1)%11==0]
        if separate(N,y):
            certified+=1
        else:
            exceptions.append(tuple(map(int,U)))
            print('candidate',m,U,flush=True)
        if reps%2000==0:
            print('progress',reps,certified,flush=True)
    print('weights',m,'representatives',reps,'separators',certified,flush=True)
    return set(exceptions)==(set(EXCEPTIONS) if len(m)==5 else set())

if __name__=='__main__':
    cases=[(4,1),(3,2),(3,1,1),(1,2,2),(2,1,1,1),(1,1,1,1,1)]
    ok=[run(m) for m in cases]
    if not all(ok):
        raise ArithmeticError('unresolved cases')
