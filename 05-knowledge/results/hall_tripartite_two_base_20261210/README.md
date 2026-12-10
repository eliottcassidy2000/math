# A super-square-root Hall obstruction from three even parts

**PROVED**, scoped lower bound; not an estimate of the actual matching deficit.
Archive continuation of the October 20
[carry-free bipartition bound](../uniform_equivariance_obstruction_20261020/PRIME_POWER_HALL_GROWTH.md).


Let $D_T$n$$ and $D_C$n$$ be the stabilizer-containment matching deficits
for tournament and switching-class types, respectively, in that note's
notation. Put
```text
n = 3^a 5^b - 1,         M = min(3^a,5^b),
gamma_p = 1 - log(p!)/(p log p),
gamma = gamma_3 + gamma_5 = 0.861429575... .
```
There is an absolute constant $c>0$ such that for $a,b\ge1$ and sufficiently
large $M$,
```text
D_T(n), D_C(n) >= c M^(1 + (1-gamma)/2).
```
In particular, take $a$ least with $3^a\ge 5^b$. Then both deficits are
$\gg n^{1/2+(1-\gamma)/4}$, with exponent $0.534642606\ldots>1/2$.
The targets in this proof are complete tripartite graphs, all three parts
positive, distinct, and even. Thus the power improvement is already in the
Eulerian sector.

## 1. Which triples witness a deficit?

The inherited
[3/5 Hall argument](../uniform_equivariance_obstruction_20261020/UNIFORM_EQUIVARIANCE_OBSTRUCTION.md)
gives $D$n$\ge |B_3\cap B_5|$ for either formulation, where $B_p$
consists of target types with full ambient Sylow-$p$ stabilizer order.
We only need to construct members of this intersection, not to classify
source types or compute a matching.

Take positive even integers `l < k` with `k+l < M`. The part sizes of
`K_(l,k,n-k-l)` are strictly ordered: the last is bigger than $M-1$
as $n+1\ge3M$. Nonadjacency recovers the parts, so their sizes classify these
graphs and every automorphism fixes each part setwise. Orient all edges
from the smaller part to the larger: the edge-reversal sign is trivial.
All vertex degrees are even because $n$ and each part size are even.

The automorphism index in $S_n$ is
`binom(n,k+l) binom(k+l,l)`. In each base $p=3,5$, the lowest
$v_p(n+1)$ digits of $n$ are all $p-1$; thus the first binomial is
a $p$-unit since `k+l<M`. The second is a $p$-unit exactly when
$k+l$ has no carry in base $p$. This last assertion follows by factoring
$(1+x)^N$ modulo $p$ into `(1+x^(p^j))^(N_j)` and comparing the
coefficient at the chosen summand. Thus our two-prime test is exactly two
simultaneous no-carry conditions on the **same** pair.

## 2. A short part makes the CRT affordable

Set `H=floor(sqrt(M)/40)` and choose `l=2,4,...,2H`. Choose even
$k$ in `[ceil(M/4),floor(M/2)]`. For sufficiently large $M$ these
choices have precisely the strict size inequalities used above. For
$p=3,5$, take $q_p=p^{L_p}$ to be the smallest power strictly larger
than $2H$; let `Q=q_3 q_5`. For fixed $l$, write $l_{p,j}$ for
its base-$p$ digit at place $j$, and put
```text
delta(l) = product over p=3,5 and 0<=j<L_p of (p-l_(p,j))/p.
```
There are exactly `Q delta(l)` good residues for $k$ modulo $Q$:
at each of the specified places there are $p-l_{p,j}$ permissible
digits, all higher places are free, and the Chinese remainder theorem
combines the two bases. Since $Q$ is odd, each good residue has exactly
one even lift modulo $2Q$. The $k$-interval contains
`>> M/Q` full blocks of length $2Q$, uniformly in $l$:
indeed $q_p\le 2pH$ means $2Q\le120H^2\le0.075M$.
Each fixed $l$ therefore contributes `>> M delta(l)` distinct
targets. No assumption of independence between the digits of $l$ in
the two bases is being made.

## 3. Average logarithmic cost, not an independence model

For each $p,j$, write $g_p(d)=\log((p-d)/p)$ for $0\le d<p$.
The digit of $2i$ at place $j$, for $1\le i\le H$,
has uniform distribution over a full block of $p^{j+1}$ consecutive
indices: 2 is invertible modulo this odd period. The incomplete block
changes the mean of $g_p$ by at most
`log(p) min(1,p^(j+1)/H)`. Summing these errors over $0\le j<L_p$
costs $O(1)$, since $q_p\le 2pH$ and the periods form a geometric
progression. The complete-block mean is
`log(p!)/p-log(p) = -gamma_p log(p)`.
By linearity alone, and $L_p\log p=\log H+O(1)$,
```text
(1/H) sum_(i=1)^H log delta(2i) = -gamma log H + O(1).
```
The arithmetic mean of `delta` is at least its geometric mean. Thus
there are `>> M H^(1-gamma)` target types overall. This proves the
claim. Strict improvement does not depend on decimal approximations:
`(3!)^2 > 3^3` and `(5!)^2 > 5^5` give each `gamma_p<1/2`.
On the balanced subsequence, $M=5^b$ and
$M^2\le n+1<3M^2$, giving the stated exponent in $n$.

## Controls and next question

For $M=25,125,625,3125,15625,78125$, the count in the displayed
intervals is respectively `1,3,16,78,981,9419`, here using
`max(1,floor(sqrt(M)/40))` in the finite controls and keeping only the
strict size inequalities. A second test used exact factorial valuations
instead of addition digits:
```python
from math import isqrt

def nocarry(k, l, p):
    while l:
        if k % p + l % p >= p:
            return False
        k, l = k // p, l // p
    return True

def factorial_v(x, p):
    out = 0
    while x:
        x //= p
        out += x
    return out

for b in range(2, 8):
    M, A, hits = 5**b, 1, 0
    while A < M:
        A *= 3
    n = A*M-1
    for l in range(2, 2*max(1, isqrt(M)//40)+1, 2):
        for k in range(2*((M+7)//8), M//2+1, 2):
            if not (l < k and k+l < M):
                continue
            u = all(nocarry(k,l,p) for p in (3,5))
            v = all(factorial_v(n,p) ==
                    sum(factorial_v(t,p) for t in (l,k,n-k-l))
                    for p in (3,5))
            assert u == v
            hits += u
    print(M,hits)
```
The map from sorted even part sizes to graph types retains the two ambient
3/5 Sylow predicates but does not parameterize the whole intersection.
The next test is whether allowing two short parts, and counting their
joint partial digit sums rather than treating those digits as independent,
improves the exponent again. Neither a matching asymptotic nor a
conclusion about arbitrary unlabelled bijections follows here.
