# Degree-57 Moore fixture: all 56 stars have a certified positive rational simultaneous cover (2026-12-10)

**Proved on the frozen fifteen-star fixture, for the linear relaxation only.** The [earlier 52-star witness](https://github.com/eliottcassidy2000/math/commit/e1d80f9c10cabd1cfee8c1e5e98bcb1f7e8c4da9) left open whether the whole branch simultaneously meets the target capacities. It does. All 56 sources from 170 through 225 have a strictly positive rational witness to the branch and full-neighbor equations, and **every one of the 2,953 eligible targets is used with total weight exactly 1**. This neither constructs a Boolean solution nor excludes a degree-57 Moore graph.

## The matrix and a rational witness specified without huge denominators

Use the same candidate filter and source rows as in the earlier result. A target is eligible for this joint test if its reverse slot for branch 2 is free and it is in a different leaf branch; all such targets are present in the candidate list of at least one source. Their load rows can be set to equality without strengthening the original 56-star linear problem: every source has one row per missing branch slot, and the total number of those slots equals the number of targets. If all target loads are at most one, this total forces them all to be one.

Let \(A\) be the binary incidence matrix of the resulting source and target equations. A source row for a branch center duplicates the corresponding branch-slot row; it is sufficient to retain the latter. Then \(A\) has 15,545 rows and 134,300 columns. Put \(b=\mathbf1\). The replay constructs an integer dependency matrix \(S\) with 404 rows:

- Within any source, each candidate covers one leaf of each of the three full reference branches. The sum of the relevant full-leaf rows of each branch agrees with the sum of the source's branch-slot rows.
- For each branch or full-leaf row type, summing that row over sources agrees with summing the load rows over the targets having that signature. The candidate's signature is independent of source whenever it is eligible.

The replay verifies \(SA=0\) and \(Sb=0\) in integer arithmetic. Let \(w_0=W/10^9\) be a rounded numerical seed. The seed is not assumed feasible, and the generator for it is not trusted for correctness: the replay checks integer bounds
\[
 \min_j W_j>16{,}000{,}000,\qquad
 \|10^9b-AW\|_2^2<100{,}000.
\]
Set \(G=AA^\top+S^\top S\). The certificate below shows \(G\succ I/2048\). The exact witness is the rational expression
\[
 w=w_0+A^\top G^{-1}(b-Aw_0).
\]
Because \(G\) respects the orthogonal splitting into \(\ker S\) and its orthogonal complement, and \(b-Aw_0\in\ker S\), this correction gives \(Aw=b\) exactly. On \(\ker S\), the matrix \(G\) is \(AA^\top\), so the correction norm is at most \(\sqrt{2048}\,\|b-Aw_0\|_2<1.5\cdot10^{-5}\). In particular every coordinate remains strictly positive. This proves the existence of an exact rational witness without printing a dense inverse or millions of digits.

## Certifying positivity independently of the solver outcome

Form \(G-I/1024\) exactly in binary64 (the sparse Gram is integral, and the shift is dyadic). Compute a candidate lower triangular factor \(L\). Its factorization routine need not be trusted: verify that the *computed* squared Frobenius norm of \(L\) is below 900,000 and that the squared Frobenius norm of the *computed* residual \(LL^\top-(G-I/1024)\) is below \(10^{-12}\). The replay checks these conditions using blocked products and no overflow or subnormal intermediates of significance.

For precision: in standard IEEE binary64 arithmetic put \(u=2^{-53}\) and \(\gamma_j=ju/(1-ju)\). Summing squares and blocks costs at most \(\gamma_{2n^2+2n}\) relatively for \(n=15545\), so the actual \(\|L\|_F^2<10^6\). A dot product has componentwise error at most \(\gamma_{2n} |L||L|^\top\); hence its spectral-error bound is at most \(\gamma_{2n}\|L\|_F^2<4\cdot10^{-6}\). The final subtractions and square sums bound the actual norm between the stored product and the exact dyadic \(G-I/1024\) by \(2\cdot 10^{-6}\) in Frobenius norm. Absolute underflow allowances are negligible at these strict thresholds. Thus \(G-I/1024\) differs from the positive semidefinite exact \(LL^\top\) by spectral norm below \(6\cdot10^{-6}<1/2048\). Weyl's bound proves the claimed strict positivity. No trust in a numerical rank decision or in LSMR convergence is needed.

## Reproduce

Regenerate adjacency with the [pinned fixture](https://github.com/eliottcassidy2000/math/blob/0d775ce0331d8843c8937dd84ffae1bf95a27c26/05-knowledge/results/moore57_fifteenth_complete_star_20261128/replay.py) via \(\texttt{python replay.py --adjacency > adjacency.txt}\). The replay checks the same adjacency SHA-256 as the 52-star result. Save the following as \(\texttt{certificate.py}\) and run \(\texttt{OPENBLAS_NUM_THREADS=8 python certificate.py adjacency.txt}\), without Python's optimization flag (assertions are checks). The largest dense array is about 1.94 GB; the residual is streamed by rows.

The measured rounded residual sum is 59,192. The factor's measured squared norm is approximately 748,090.82, and the computed factor residual has squared Frobenius norm approximately (2.05\times 10^{-24}), far below the certified threshold.

```python
import sys
from collections import defaultdict
from hashlib import sha256
import numpy as np, scipy.sparse as sp
from scipy.linalg import cholesky
assert np.finfo(np.float64).eps==2**-52
file=sys.argv[1]
assert sha256(open(file,'rb').read()).hexdigest()=='57ec13570bd482264f98119e52754d6d1fbb43a1b519c7428cb46b7b3f61e52d'
adj=[set(map(int,l.split()[1:])) for l in open(file).read().splitlines()[1:]]
F,D,N=58,56,3250
branch=lambda v:(v-F)//D
full={i for i in range(N) if len(adj[i])==57}
occupied=[{branch(v) for v in a if v>=F} for a in adj]
def ball(x,d):
    S={x}
    for _ in range(d): S=S.union(*(adj[u] for u in S))
    return S
def build(x):
    b2,b3=ball(x,2),ball(x,3)
    missing=set(range(57))-occupied[x]-{branch(x)}
    valid=[v for v in range(F,N) if v not in full|b3 and branch(v) in missing and branch(x) not in occupied[v]]
    ur=full-b2
    assert all(adj[u]<=ur for u in valid)
    cols={v: sorted([('branch',branch(v)),*(('full',w) for w in adj[v])]) for v in valid}
    rows=defaultdict(list)
    for v, keys in cols.items():
        for a in keys:rows[a].append(v)
    assert set(rows)=={('branch',b) for b in missing}|{('full',w) for w in ur}
    return cols,list(set(tuple(r) for r in rows.values()))
xs=range(170,226); ref=(0,28,56)
row={};cols=[];relocal=[];bykey=defaultdict(list);targs=defaultdict(list)
for x in xs:
 c=build(x)[0]
 for v,keys in c.items():
  assert [j for ty,j in keys if ty=='full' and j<58]==[branch(v)+1]
  ks=[k for k in keys if k[0]=='branch' or k[1]>=58]
  assert len(ks)>=4
  col=[]
  for k in ks:
   z=(x,k)
   if z not in row:
    row[z]=len(row);bykey[k].append(row[z])
   col.append(row[z])
  cols.append((col,v,tuple(ks)))
 for j in ref:
  re=[(k,1) for (xx,k) in row if xx==x and k[0]=='branch']
  re+=[(k,-1) for (xx,k) in row if xx==x and k[0]=='full' and branch(k[1])==j]
  relocal.append([(row[x,k],v) for k,v in re])
possible=sorted(set(v for _,v,_ in cols)); assert set(possible)=={v for v in range(F,N) if branch(v)!=2 and 2 not in occupied[v]}
targetid={v:len(row)+i for i,v in enumerate(possible)}
A_r=[];A_c=[]
for j,(col,v,ks) in enumerate(cols):
 col.append(targetid[v]);A_r+=col;A_c+=[j]*len(col)
 if v not in targs:
  for k in ks:targs[k].append(targetid[v])
  targs[v]=None
R=[]
for k,inds in bykey.items():R.append([(i,1) for i in inds]+[(u,-1) for u in targs[k]])
R+=relocal
m=len(row)+len(possible);n=len(cols)
Ar=sp.coo_matrix((np.ones(len(A_r),dtype=np.int32),(A_r,A_c)),shape=(m,n)).tocsr()
Rr=[];Rc=[];Rd=[]
for i, rr in enumerate(R):
 for j,d in rr:Rr.append(i);Rc.append(j);Rd.append(d)
S=sp.coo_matrix((Rd,(Rr,Rc)),shape=(len(R),m),dtype=np.int32).tocsr()
print('shape',m,n,'rel',len(R),'error',(S@Ar).nnz,'rbad',np.max(abs(S@np.ones(m,dtype=np.int32))),flush=True)
assert (m,n,len(R),len(possible))==(15545,134300,404,2953)
assert not (S@Ar).nnz and not np.max(abs(S@np.ones(m,dtype=np.int32)))
from scipy.sparse.linalg import lsmr
seed=lsmr(Ar,np.ones(m),atol=1e-13,btol=1e-13)[0]; W=np.rint(10**9*seed).astype(np.int64)
r=np.full(m,10**9,dtype=np.int64)-Ar@W
print('certificate integers',W.min(),W.max(),int(r@r),abs(r).max(),flush=True)
Gs=(Ar@Ar.T+S.T@S).astype(np.float64).tocsr()
G=Gs.toarray(order='F')
G.flat[::m+1]-=1/1024
print('gram ready',G.nbytes,flush=True)
L=cholesky(G,lower=True,overwrite_a=True,check_finite=False)
normsq=0.0
for start in range(0,m,64):
   Z=L[start:start+64]
   normsq+=float(np.sum(Z*Z))
assert normsq<900000
errsq=0.0
for start in range(0,m,96):
   Y=Gs[start:start+96].toarray()
   for j in range(Y.shape[0]):Y[j,start+j]-=1/1024
   e=L[start:start+96] @ L.T-Y
   errsq+=float(np.sum(e*e))
assert errsq<1e-12
assert m<16000 and W.min()>16000000 and int(r@r)<100000
print('checked',normsq,errsq,flush=True)

```
