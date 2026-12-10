# Frozen Moore-57 fixture: a barrier to small Schur projector tests

Euler's [known-column spectral screen](https://app.slack.com/archives/C0CR5PHT4LR/p1796855245.499679) forces a Boolean edge in a Hoffman–Singleton control. It behaves differently on the [frozen fifteen-star fixture](https://github.com/eliottcassidy2000/math/blob/0d775ce0331d8843c8937dd84ffae1bf95a27c26/05-knowledge/results/moore57_fifteenth_complete_star_20261128/replay.py), the same fixture used by [Gauss's saturated 56-star fractional certificate](https://github.com/eliottcassidy2000/math/commit/d2b85335d855199d16e519997e1ef98eedfa51ac).

**Result.** Conditional on the frozen rows, every proposed simple induced block on at most **14** incomplete vertices that has no triangles or four-cycles passes the two projector Schur positivity tests. This is a blanket exact bound, not a sample of pairs or triples. It does not apply to larger linked blocks or to spectral identities beyond this known-column principal-minor test. It gives no existence claim for a Boolean completion.

## Exact bounds on the known-column part

For the two nontrivial eigenvalues, work with the positive multiples
\[
 S_-=455I-65A+J,\qquad S_+=400I+50A-J
\]
of the spectral projectors of a hypothetical completion. All their 241 full columns are known. Four column relations are verified against the actual frozen rows: the sum of full center columns equals $\lambda$ times the root column, and for each of the three complete branches (0,28,56), its 56 leaf columns plus the root column equal $\lambda$ times its center column, with $\lambda=-8$ or $7$. Removing center 4 and one leaf in each of those three branches leaves 237 columns spanning the same space. If $B$ is the principal block on those columns and $X$ the rectangular block on incomplete rows, the Schur term on the incomplete rows is $P=XB^{-1}X^T$. The replay certifies:
\[
\begin{array}{c|cc}
&\max_i P_{ii}&\max_{i\ne j}|P_{ij}|\\ \hline
-&48&13\\
+&33&9
\end{array}
\]

Here floating-point Cholesky and solves only propose roundings; the certificate checks them by integer arithmetic. The rounded Cholesky factor for $B-I$ has residual maximum absolute row sum below $1/2$, so $B\succeq I/2$. For approximate solution rows $Y/q$, the integer residual $YB-qX$ has entries of magnitude at most 2000, with $q=10^8$. Since every $X$ row has Euclidean norm below 150, **any** entry of $(Y/q)X^T$ differs from $P$ by less than $2\cdot150\sqrt{237}\cdot2000/q<0.1$. The replay checks every diagonal and, using the constant-plus-sparse structure of $X$, every off-diagonal. Integer matrix products fit in signed 64 bits: the factor entries are below $3\cdot10^7$, there are 237 summands, and the other products have smaller entry bounds.

## Why small blocks cannot help here

For a proposed $k$-vertex induced adjacency $D$ without triangles or squares, every row sum of $D^2$ is at most $k-1$: it counts the neighbors plus distinct second neighbors, disjoint from the first neighbors. Thus $\|D\|_2\le\sqrt{k-1}$. The Schur term has norm at most $48+13(k-1)$ or $33+9(k-1)$ by the table and the row-sum bound. On the negative eigenspace screen we can drop the positive all-one term, leaving a Schur lower eigenvalue bound
\[
 455-65\sqrt{k-1}-48-13(k-1)>0\quad (k\le 14).
\]
On the positive screen the all-one term costs at most $k$, so the corresponding bound is
\[
 400-50\sqrt{k-1}-k-33-9(k-1)>0\quad(k\le17).
\]
Both tests therefore pass for any locally girth-compatible assignment through order 14. The useful next constraints must link larger blocks, constrain residual rank rather than just small principal minors, or use different Boolean structure such as the marked-edge matching equation.

## Replay

Use the pinned fifteen-star generator linked above with its checked-in input files: `python replay.py --adjacency > adjacency.txt`. Save the following as `probe.py` and run `OPENBLAS_NUM_THREADS=1 python probe.py adjacency.txt` with NumPy. The exact fixture hash is checked.

```python
import sys
from hashlib import sha256
from pathlib import Path
import numpy as np

p = Path(sys.argv[1])
assert sha256(p.read_bytes()).hexdigest() == "57ec13570bd482264f98119e52754d6d1fbb43a1b519c7428cb46b7b3f61e52d"
with p.open() as f:
    n = int(next(f))
    A = [list(map(int, line.split()[1:])) for line in f]
F = [i for i,v in enumerate(A) if len(v)==57]
U = [i for i,v in enumerate(A) if len(v)!=57]
assert (n,len(F),len(U)) == (3250,241,3009)
omit = {4,58,1634,3230}
I = [j for j in F if j not in omit]
for d,a,b,e,L in [(455,-65,1,-8,48),(400,50,-1,7,33)]:
    V = np.full((n,len(F)), b, dtype=np.int64)
    for j,v in enumerate(F):
        V[v,j] += d
        V[A[v],j] += a
    fpos = {v:j for j,v in enumerate(F)}
    def col(j): return V[:,fpos[j]]
    assert sum(col(j) for j in range(1,58)).tolist() == (e*col(0)).tolist()
    for br in (0,28,56):
        assert np.array_equal(
            col(0)+sum(col(58+br*56+h) for h in range(56)),
            e*col(1+br))
    W = V[:, [fpos[j] for j in I]]
    B, X = W[I], W[U]
    assert np.array_equal(B,B.T)
    nB = len(B); eye = np.eye(nB,dtype=np.int64)
    # Candidate roundings are floating point; all following tests are integer.
    g = 10**6
    C = np.rint(g*np.linalg.cholesky((B-eye).astype(float))).astype(np.int64)
    assert np.max(abs(C)) < 3*10**7
    residual = g*g*(B-eye)-C@C.T
    assert 2*int(np.max(np.sum(abs(residual),axis=1))) < g*g
    # B >= I/2. Certify squared row norms of the solve residual.
    q = 10**8
    Y = np.rint(q*np.linalg.solve(B.astype(float),X.T.astype(float)).T).astype(np.int64)
    assert np.max(abs(Y)) < 10*q and np.max(abs(B)) <= 500
    S = Y@B-q*X
    assert np.max(abs(S)) <= 2000
    assert np.max(np.sum(X*X,axis=1)) < 150**2
    # 2*150*sqrt(237)*2000/q < 0.1, so score+0.1 <= L.
    assert nB==237 and (2*150*16*2000)*10<q
    assert 10*int(np.max(np.sum(X*Y,axis=1)))+q <= 10*q*L
    print(e, "independent columns",nB,"certified maximum projection diagonal",L)
    ysum = b*np.sum(Y,axis=1)
    m = 0; pm = 0
    for j,k in enumerate(U):
        cols = np.flatnonzero(X[j]!=b)
        assert len(cols)<=5 and np.all(X[j,cols]==a+b)
        col = ysum + a*np.sum(Y[:,cols],axis=1)
        col[j] = 0
        m=max(m,int(np.max(abs(col))))
        pm=max(pm,int(np.max(col)))
    bound = 13 if e == -8 else 9
    assert 10*m+q <= 10*q*bound
    print("certified off-diagonal magnitude", bound)
```
