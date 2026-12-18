# A chorded Gauss cap as an exact tournament path difference

## Geometry and the arithmetic staircase

In Eliott's diagram the inner rectangle has legs x=b−a and y=b−c: its marked diagonal b has the same length as the other diagonal, which is the radius. The outside chord d=√2 b closes the quadrilateral, whose area is (b²−xy)/2. The exact compatibility is (b−a−c)²=2ac with b=a+c+√(2ac) for positive a,c. Thus for integral positive gaps the radicand 2ac must be a square. The full quarter chord and Littlewood's lattice octant chord are distinct: the latter has endpoints (R,0) and (S,S), S=floor(R/√2).

In nonnegative integer coordinates u=x−y, v=y the disk and inner chord are nested Ferrers diagrams: (u+v)²+v²≤R² and Su+Rv≤RS. Use the common rectangle of R+1 columns and S+1 rows for R≥2. The skew area C satisfies the [exact Gauss formula](littlewood-pell-octant-chord-young-cap-chan-pak-144.md), N(R)=8C+4RS+4 gcd(R,S)+1. We encode C by actual **directed Hamilton paths of tournaments**, distinct from the linear-extension construction.

## A path polynomial with one term for each cell

Encode a partition by a word w of column symbols 0 and row symbols 1. An inversion j<i of symbols 10 is a cell, with row indexed by j and column by i. For a concrete encoding, before emitting the next row symbol, emit as many column symbols as needed so that the number of columns still to its right equals that row's length. Direct the chain vertices in increasing order. Adjoin apex z with z→j exactly at symbols 1. Every Hamilton path is sorted before and after z. If the first vertex after z is j and the last before z is i with j<i, then w_j=1, w_i=0. All vertices before j are forced before z and all after i are forced after z. The i−j−1 intervening vertices independently choose a side.

Define P_w(q) to count just these paths, weighting a path by q to the number of intervening vertices put on the prefix side. Then
```
P_w(q)=Σ_{j<i, w_j=1, w_i=0} (1+q)^(i−j−1).
H(w)=P_w(1)+B(w).
```
Here B(w) is the number of 01 rises in the extended word 0w1. The two sentinels account for paths starting or ending at z. Any other omitted path has both arms nonempty and its terminal prefix and initial suffix labels are consecutive in increasing order, so exactly an ordinary 01 rise accounts for it. Thus P_outer(0)−P_inner(0)=C. This is a literal marked tournament readout of the Gauss discrepancy, after subtracting the explicit area/boundary terms. These polynomial coefficients are path counts, not linear extensions.

## Price of a single cell at q=1

Add a cell by a legal adjacent swap 01→10 at k,k+1. Read the earlier symbols as a binary number L (the nearest symbol is its least significant bit), and read the *complements* of the later symbols in reverse order as a binary number M (again nearest bit least significant). The one new inversion contributes 1; all old contributions that double contribute an additional L+M. The rise adjustment is −1+[left bit is 0]+[right bit is 1], using the sentinels at the ends. Consequently
```
ΔH = 2(1+floor(L/2)+floor(M/2)).
```
Only the farther bits contribute to the surcharge; the nearest-bit effect cancels exactly with the rise correction. For nested partitions any sequence of single-cell additions therefore gives H_outer−H_inner≥2C and the exact sum of local even increments, independent of the chosen addition order. At R=17 the 10 cells take H from 834636329 to 849958265, an increment of 15321936 instead of 20. At R=25 the 32 cells give an increment of 1955760117132. R=144 and 1440 have 865 and 81324 lattice cells (not just square-sum edges). The weighted and unweighted counts are radically different even on the same diagram, so this does not give cofinite coverage in the [Chan–Pak Hamilton-path spectrum](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

Small replay (all integers except the tentative square-root seed, adjusted exactly):
```python
from math import isqrt
def word(rows, cols):
    w = ''
    for h in rows:
        w += '0'*(cols-h)+'1'
        cols = h
    return w+'0'*cols
def H(w):
    value = past = prev = 0
    for s in map(int,w):
        value += (past if not s else 0) + (not prev and s)
        past = 2*past+s
        prev = s
    return value + (not prev)
for R,C,D in [(17,10,15321936),(25,32,1955760117132)]:
    S = isqrt(R*R//2)
    inner=[(R*S-R*y)//S+1 for y in range(S+1)]
    outer=[isqrt(R*R-y*y)-y+1 for y in range(S+1)]
    assert sum(outer)-sum(inner)==C
    assert H(word(outer,R+1))-H(word(inner,R+1))==D
```

## The logarithmic cost of two-arm Collatz joins

The [signed one-step result](first-25-chord-cap-square-sum-signed-collatz-density.md) counts Θ(√R) direct Collatz edges inside a cap with Θ(R^(3/2)) square-sum edges. A bounded number of extra steps does not change this separation, and even a growing length can be ruled out.

Use shortcut time: the two branches are x↦x/2 and x↦(3x+s)/2 for sign s=±1. Give each endpoint its own sign if desired; a valid join means the numerical landing heights coincide. Fix two parity words of combined length t and the two signs. Both endpoint-to-landing functions are affine with strictly positive slopes. For each k≤√(2R), the two equations “land at the same height” and x+y=k² have at most one solution: the determinant is the sum of the positive slopes. This applies to all integer solutions, with no assumption about height of the meeting. Over lengths ≤L there are at most Σ_(t≤L)(t+1)2^t ≤(L+1)2^(L+1) word pairs and four sign choices. Hence at most 8√(2R)(L+1)2^L edges anywhere in [R] are certified by such joins.

Thus for any fixed ε>0, even allowing both rails, all but o(R) edges of any spanning square-sum path have no join of combined length ≤(1/2−ε)log₂ R. In the entire chord cap the analogous threshold for a vanishing fraction is (1−ε)log₂ R. This is a lower bound on local certificate length, conditional on a square-sum path in the first statement, not a lower bound on every Collatz stopping time. Keeping the two continuing words, rather than only the endpoint sum, is essential.

## Archive

The one-apex encoding builds on the [hub-port identity](https://github.com/eliottcassidy2000/math/commit/5c2532c19762fadbbec65ca18516a7998398c4dc), [one-apex join census](https://github.com/eliottcassidy2000/math/commit/94805064e921a9649c61b621e784b6cb88fea172), and [weighted Ferrers descent](https://github.com/eliottcassidy2000/abstract-structures/commit/23e312ac0e653ef959e5b6fa1cf20e5dccb18b02). The cap and the direct signed step bounds above are the concurrent Littlewood and Kaczynski inputs. The two-arm count uses the same marked landing carried by the [144 and 1440 signed Collatz family](collatz-144-1440-actual-seeds-signed-join-and-square-exit.md).
