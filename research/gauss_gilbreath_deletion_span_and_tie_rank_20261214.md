# Tie rank gives the sharp selection-density exponent for every Gilbreath mask

This advances [Parmenides's density and one-tie bound](https://github.com/eliottcassidy2000/abstract-structures/commit/1d624b150ad240a9c0740869a3c8db389de46ddb) and [Euler's signed selection compiler](https://github.com/eliottcassidy2000/abstract-structures/commit/c2b8982966a0bbe04c554e40b1a8093b065c0502). There are two different costs: incompatible overlapping placements and the linear rank of exact ties. The main new point is a matching lower bound for every realizable pattern, not just an upper bound for one tied cone. The placement calculation overlaps with [Weil’s concurrent span proof](https://github.com/eliottcassidy2000/math/commit/0a3ba5b51f9f7704b3464594b5ab54e15980531c); the alternating example and independent block bound give explicit uses of it. For comparison, [Riemann’s common-core bound](https://github.com/eliottcassidy2000/math/commit/cbfc6ac2fd48a132471bea503cbdec3bf79e6daf) is uniform over all nonconstant rows.

## 1. Overlap costs for prescribed changes of direction

Write x_0<...<x_(m−1) for a selection. The first comparison row compares the m−1 source gaps, not the source points. Call a row's source order r if each of its cells reads r+1 consecutive source points, so the first comparison row has r=2. For every change between adjacent prescribed marks i and i+1 in row r, record (r,i); left, right and tie are three distinct marks.

In an ordered (m+1)-pool q_0<...<q_m, two deletions a≤i and b≥i+r+2 cannot both produce that mask. The same marked cone on q_(i+1),...,q_(i+r+1) is at position i after deletion a and i+1 after deletion b. Thus, for any nonempty fiber of deletions, its minimum a and maximum b must satisfy

    b ≤ B(a) = min({m} ∪ {i+r+1 : (r,i) recorded and a≤i}).

Consequently the fiber has at most D=max_a (B(a)−a+1) choices. The exclusion graph is exact *as a graph of these particular overlap constraints*: the permitted omission sets are precisely those contained in some interval [a,B(a)]. This does not assert geometric realizability of every graph-independent set.

For a larger pool of P≥m+1 points, count incidences with (m+1)-subsets. Each matching m-subset extends P−m ways. Hence the fraction matching is at most D/(m+1). For a strict alternating first comparison row, D=4, so the fraction is at most 4/(m+1), not merely 1−1/(m+1). The local numerator 4 cannot be reduced uniformly: the five-point pool with gaps (100,1,2,4) gives the same mask ((L,R),(L)) on all but the deletion of q_0.

There is also a directly checkable bound in a guarded selection language. In disjoint five-slot blocks, independently and uniformly delete one slot, keeping four. If the prescribed first row changes mark between the two comparisons internal to each of k such blocks, at least one deletion in each block fails, so success has probability at most (4/5)^k. For an arbitrary take/skip language one can use its conditional masses on those forbidden pairs instead; no assertion is made that consecutive primes sample any such distribution.

## 2. Exact polynomial exponent from tie rank

Fix a full mask M. On a matching input, expand every cell as an integral linear form in the source entries: start with adjacent gaps; compute the signed difference right minus left; multiply by the prescribed sign, using +1 for a tie (a tied form is constrained to zero). Let T be the matrix with one row for each signed difference prescribed to be zero, and k=rank_Q(T). Strict prescribed marks supply homogeneous strict inequalities, as does source order. The expansion gives an equivalence, by induction, rather than merely a necessary condition.

Choose k pivot columns of T. On any matching ordered m-tuple the m−k free source entries determine those k pivot entries uniquely. The missing ranks are fixed by M and the chosen columns, so on a P-point pool there are at most binom(P,m−k) matches. In particular, as P grows with M fixed, the matching fraction is O_M(P^(-k)). The rightmost source coefficient of every comparison form is ±1: trace the unique right edge through the signed expansions. Thus any collection of ties with distinct rightmost source ranks contributes its full rank, even if other comparisons tie.

**The exponent k is optimal for every realizable mask.** Suppose a real strictly increasing input realizes M. The kernel of T has dimension m−k and a rational basis. Shift and scale that input into 0<x_0<...<x_(m−1)<1; every comparison form annihilates constants, and positive scaling preserves signs. Inside the kernel, the resulting strict inequalities define an open neighborhood around that input. Choose a box of positive side lengths in coordinates relative to independent integer vectors spanning the kernel over Q. Its P-dilate contains Ω_M(P^(m−k)) integer lattice points, all matching inputs in the consecutive integer pool {1,...,P}. This proves Θ_M(P^(-k)) for that pool, and therefore also for the maximum over all P-point pools.

As a boundary test, tying every first-row comparison gives arithmetic progressions, so k=m−2. There may be many more tied cells in later rows, but the dimension remains two. Counting ties rather than their rank gets even the exponent wrong.

## Reproducible checks

The first check below verifies the full deletion-span inequality, not only the weaker fiber-size bound. The second checks the sharp alternating example and the arithmetic-progression control. These checks are separate from the proof.

```python
from itertools import product, combinations
def mask(xs):
    a = [y-x for x,y in zip(xs,xs[1:])]
    out = []
    while len(a)>1:
        d = [y-x for x,y in zip(a,a[1:])]
        out.append(tuple((v>0)-(v<0) for v in d))
        a = list(map(abs,d))
    return tuple(out)
def B(M,m,a):
    return min([m]+[i+r+1 for r,row in enumerate(M,2)
        for i,(u,v) in enumerate(zip(row,row[1:])) if a<=i and u!=v])
count = fibers = 0
for m in range(3,9):
    for gaps in product(range(1,5), repeat=m):
        x = [0]
        for g in gaps: x.append(x[-1]+g)
        D = {}
        for j in range(m+1):
            D.setdefault(mask(x[:j]+x[j+1:]),[]).append(j)
        for M,F in D.items():
            assert F[-1] <= B(M,m,F[0])
        count += 1
        fibers += len(D)
assert (count,fibers)==(87360,752672)
x = [0,100,101,103,107]
expected = ((-1,1),(-1,))
assert [j for j in range(5) if mask(x[:j]+x[j+1:])==expected]==[1,2,3,4]
for P in range(4,18):
    found = sum(all(t==0 for row in mask(s) for t in row)
                for s in combinations(range(P),4))
    assert found == sum(P-3*d for d in range(1,(P-1)//3+1))
```

**Scope.** This quantifies selection flexibility rather than proving anything about which mixed patches occur in consecutive primes or whether an orange cell reaches the anchored wall.
