# Sharp all-depth central-binomial stability for near-maximal Gilbreath apices
2026-12-23. Closes the remaining factor-of-two gap in [Heraclitus's square-root stability](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-gilbreath-near-maximal-square-root-stability.md), using a single marked first-hit path and the same residue-budget logic as the Zero-Regiment Collatz repair.

**Theorem.** For any tape of length t+1 in [0,M], t>=1, let its t-th absolute-difference apex be M-delta. Then
```
 max_i dist(x_i,{0,M}) <= binom(t-1,floor((t-1)/2))*delta.
```
The constant is attained, for every t. In particular the previous sum of central binomial coefficients can be replaced by exactly its final term.

## 1. Retain the marked hot seam
Trace the larger child backward at each row. Write d_r for its deficit from M and b_r for its cold sibling; then d_(r+1)=d_r+b_r, so delta=d_0+sum b_r. This is one nonnegative physical budget.

For the right-hand side of the seam keep e_r(j)=dist(z_(r,h_r+j),M Z), j>=1. The triangle inequality on the circle modulo M gives the precise prior recurrence, read from apex toward the original row:
```
 L: e_r(j)<=b_r+sum_{l=1}^{j-1} e_(r+1)(l)
 R: e_r(j)<=d_r+sum_{l=1}^j     e_(r+1)(l).
```
Here L means the marked child is left; that increases right width by one. R keeps that width unchanged. The initial apex width on this side is zero. Reflection handles the other side. All coefficients on the original independent sources d0,b_r are nonnegative and nondecreasing in j, so for the right side it suffices to bound the final offset q, the total number of L moves. Write k=t-q for the number of R moves.

A constant injected into a row inequality and then passed through l later strict sums (L) and m later weak sums (R) has coefficient binom(q-1+m,l+m) at the final q-th offset, zero when q<=l. This is the elementary generating series z^(l+1)/(1-z)^(l+m+1). At R number i (counting from the apex), with Q_i L moves preceding it, that coefficient is
```
 binom(t-1-i, Q_i-1).
```
The top index decreases with i, while Q_i-1 increases. At a particular L injection preceded by i R moves and Q_* L moves, the coefficient is binom(t-1-i,Q_*).

## 2. A monotone binomial alignment lemma
If integer indices a_i are nondecreasing and unimodal row modes m_i are nonincreasing, there is one integer a lying in every closed interval between a_i and m_i. Indeed any two of these intervals overlap: for i<j, neither can lie strictly to the left of the other, because a_i<=a_j but m_i>=m_j. In one dimension pairwise intersection gives joint intersection. Moving each a_i to that common a cannot reduce any of the binomial row values. This includes zero terms outside binomial range, treating binom(n,-1)=0. For a binomial row shifted by +1 in its lower index, shift its mode down by one as well.

Apply to source d0: it enters every R, no L. Its total coefficient is at most
```
 sum_{i=1}^k binom(t-1-i,a)
 = binom(t-1,a+1)-binom(q-1,a+1)
 <= B_(t-1),
```
for some constant a (a=-1 is trivial), using the hockey-stick identity. The same bounds any source b_s that enters just a subset of those R rows.

If b_s enters its own L, the R injections preceding this move (on the apex-to-row-zero path) are numbered i=1,...,I, and its own lower index is Q_*. The earlier lower indices Q_i-1 are <=Q_*-1. Treat the last L term as a shifted binomial row with lower index Q_*-1 and mode floor((t-1-I)/2)-1. The mode sequence is still nonincreasing and the lower-index sequence nondecreasing. Alignment gives an upper bound
```
 sum_{i=1}^I binom(t-1-i,a) + binom(t-1-I,a+1)
 = binom(t-1,a+1) <= B_(t-1).
```
If I=0 this is just one binomial. Thus the cold sibling's own injection and all its propagated hot-side appearances consume one common binomial budget, not the sum of independent central estimates. Since delta is the sum of the sources, every raw error on either side is at most B_(t-1)*delta; the marked raw cell's own deficit is at most delta.

## 3. Sharpness
Use the Newton-tail example from the previous work: x=(M, epsilon*binom(i,k) for i=0,...,t-1), k=floor((t-1)/2), epsilon sufficiently small that the nonhot row entries stay below M/2. Ordinary forward differences of the tail are nonnegative; along the hot left endpoint the accumulated loss is exactly epsilon, occurring at the k-th tail difference. The final apex is M-epsilon and largest raw disk distance is epsilon*B_(t-1). Thus the upper bound is exact.

At t=16 the exact coefficient is 6435, replacing the earlier certified 13495 and old 65536. A raw interior mark at distance rho from {0,M} vetoes the top rho/6435 of the possible apex interval at that depth. No assertion of consecutive-prime adjacency or Gilbreath itself is made.

## Independent finite coefficient replay
```python
from math import comb
from itertools import product
for t in range(1,13):
    best=0
    for moves in product((0,1),repeat=t): # 1=L, 0=R
        e=[];q=0
        for r in range(t-1,-1,-1):
            L=moves[r]
            q+=L
            new=[]
            for j in range(q):
                row=[0]*(t+1) # sources d0,b0,...,b_(t-1)
                if L:row[r+1]=1
                else:
                    for s in range(r+1):row[s]=1
                for l in range(j+(not L)):
                    for s in range(t+1):row[s]+=e[l][s]
                new.append(row)
            e=new
        best=max([best]+[v for row in e for v in row])
    assert best==comb(t-1,(t-1)//2)
```
Independent integer JS replay through t=14 agrees. The proof works for all real nonnegative input tapes and every depth. Three archive bridges: [Heraclitus's near-maximal moving-seam proof](../research/heraclitus-gilbreath-near-maximal-square-root-stability.md), [Sun binomial period audit](../04-computation/sun_2468_local_density_independent_audit_thm4027.py), [Ferrers staircase switches](https://github.com/eliottcassidy2000/math/commit/db2050da6143cc3b73acea3112169e0425a1d015). The new alignment lemma is a literal one-dimensional Ferrers transport: the advancing lower index and retreating mode share one exact cut. It realizes the Zero-Regiment principle of carrying the same initial defect budget, without postulating a fixed-width dynamical closure.
