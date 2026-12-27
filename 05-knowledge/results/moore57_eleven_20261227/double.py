"""Check simultaneous exceptional waves at both roots."""
from itertools import permutations, combinations, product
import numpy as np
from jordan import W, EXCEPTIONS, moments, separate
_,M,y=moments((1,1,1,1,1))
passes=0
rows=np.array(list(product(range(5),repeat=5)))
perm=np.array(list(permutations(range(5))))
count=0
pairs=list(combinations(range(5),2))
for u in EXCEPTIONS:
    a=W[list(u)]
    q=rows[a[rows,np.arange(5)].sum(axis=1)%11==0]
    for v in EXCEPTIONS:
        for j in range(5):
            for d in (2,-2):
                inds=(j+d*np.arange(5))%5
                b=W[list(v)][:,inds][perm]
                ok=b[:,q,np.arange(5)].sum(axis=-1)%11==0
                count+=len(ok)
                for p in np.flatnonzero(ok.sum(axis=1)>=25):
                    z=q[ok[p]]
                    if all(len(set(5*z[:,s]+z[:,t]))==25 for s,t in pairs):
                        passes+=1
                        if separate(M[(a[rows,np.arange(5)].sum(axis=1)%11==0)][ok[p]],y):continue
                        raise AssertionError(('unseparated',u,v,j,d,perm[p],len(z)))
print('ordered alignments',count,'pair cover',passes)
