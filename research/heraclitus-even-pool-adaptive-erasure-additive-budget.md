# Flagged erasures add exactly one physical attempt in large even-pool slabs

[Neményi's fixed-bank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/06a80e919ad9993616a309165468bcffc6a8ea81/concepts/curvature-and-duality/even-pool-fixed-read-all-fault-asymptotic.md) gives the second-order term floor((2e+s)/2) log₂ log₂ n for e wrong and s erased reports. With feedback the second-order term is only **e log₂ log₂ n** for fixed e,s, including with unknown global calibration. In fact there is an exact finite reduction whenever there are enough physical copies of each query:
```
A_phys(n,e,s) = A_logical(n,e,0)+s
if A_logical(n,e,0)+s ≤ M_min(n).
```
Here the two optima use the same sign convention (known or unknown calibration), logical queries are nonempty proper even pools with unlimited repeats, and a physical edge is never reread. The exact common supply for n=2m is
```
M_min(n) = (1/4)·binom(m−1,(m−1)/2)·binom(m+1,(m+1)/2)    (m odd).
```
This explains the one-at-a-time erasure cost in [Gauss's named finite examples](https://github.com/eliottcassidy2000/math/blob/cd195319146a170d194666baeed6642525e8fa75/research/gauss-ten-name-even-pool-adaptive-lies-and-erasures.md), without assuming that the pure-lie logical optimum equals the ordinary transcript counting bound.

## Exact number of distinct physical edges for one logical pool

Under [the original query map](https://github.com/eliottcassidy2000/math/blob/e2a43c6cd3aab6973162664623bdae67fdb2be05/research/riemann-odd-slab-even-pool-physical-read-budgets.md), a physical edge asks the symmetric difference of its two m-subset representatives. For a fixed 2j-pool, choose a j-subset in it to place only in the first representative, and choose a shared (m−j)-subset of its complement. The opposite difference side goes only in the second representative. Exactly four such ordered choices give each unordered physical edge: swap the chosen representatives, complement both, or do both, besides the identity. These four are distinct since the pool is neither empty nor all names. Complementing just one representative gives the complementary pool rather than the given pool, so there are no further identifications. Thus the exact supply for that pool is binom(2j,j)binom(2m−2j,m−j)/4.

A pool and its complementary pool are the same supply of edges, with a known flip of every answer, including when calibration is unknown. Partition supplies by these unoriented question types. The consecutive ratio for the central binomial factors B_j=binom(2j,j) is 4−2/(j+1), increasing, so B_j B_(m−j) is minimized when j is closest to m/2. This gives the formula above; Stirling yields M_min(n)∼2^n/(π n).

## Matching lower and upper reductions

For a lower bound, erase the first s attempts. The rest of the adaptive policy induces an ordinary logical strategy with at most q−s calls and e lies, by simulating those prescribed erasures and ignoring physical availability. Thus q≥A_logical+s. For the reverse inequality, simulate an optimal pure-lie logical strategy. If a reply is flagged as erased, use a fresh physical edge in the same supply and ask again, until the first nonerased reply. Feed only that reply to the logical policy. There can be no more than s extra attempts and no more than e corrupted logical replies. Along any execution each supply is called no more than the total bound A_logical+s, so the minimum supply condition suffices, even when a strategy revisits a pool or its complement many times. Outside the supply condition the lower bound still holds, but this proof gives no upper bound.

For fixed e, the transcript lower bound for N hidden states (N=n or 2n) is N Σ_(i≤e) binom(q,i)≤2^q, padding early leaves if necessary. This holds for adaptive questions because the lie positions can be recovered from a transcript once the true state is given. Neményi's fixed even-pool bound at s=0 supplies the matching second-order upper bound for A_logical, namely log₂ n+e log₂ log₂ n+O_e(1). Since the supplies grow exponentially, the exact reduction applies for any fixed s and more generally whenever s plus this pure-lie budget fits the formula. For fixed s≥2 the fixed-versus-adaptive gap is consequently floor(s/2) log₂ log₂ n+O_(e,s)(1), without any change to the known finite even-pool obstructions at the pure-lie stage.
