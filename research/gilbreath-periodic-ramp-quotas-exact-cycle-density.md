# Periodic ramp quotas: the exact density certified by a whole bank

The [overlap-aware finite quota method](https://github.com/eliottcassidy2000/math/blob/a170c8576699e6c357abe971db164c8cb8e7d849/research/gilbreath-seven-prime-ramp-quota-bound-678.md) counts physical labels only once. A periodic quota bank can also be solved *exactly in density* without choosing an artificial period boundary. The dual certificate is a cycle of prefix constraints, not necessarily a disjoint list of extinction windows.

Let P be the period. Each interval [a,a+ℓ−1] requires at least w marked integer sites, 0≤w≤ℓ, and repeats under translation by P. Use prefix-sum vertices i mod P. Each quota gives an edge a→a+ℓ with displacement ℓ and weight w. For each site i add a forward unit displacement edge of weight 0 and a backward unit displacement edge of weight −1; these enforce binary capacity. For a cycle C in the quotient retain the *integer* total displacement L(C) and weight W(C). The minimum achievable asymptotic marked-site density is exactly
```
μ = max { W(C)/L(C) : C a simple quotient cycle with L(C)>0 }.
```

**Lower bound.** Lift a cycle with L>0 and sum its prefix constraints along repeated copies. This yields at least W marks for each L sites on the repeated run. The forward unit cycle gives μ≥0, and every edge weight is at most its displacement (including −1 on a backwards edge), so μ≤1. The cycle bound also gives μ times the length minus a fixed endpoint loss for any long segment containing the needed lifts.

**Upper bound and binary attainment.** Give each edge adjusted weight w−μℓ, including signed ℓ for unit moves. Positive-displacement simple cycles are nonpositive by definition. If the total displacement is nonpositive, W≤L and μ≤1 suffice. Hence there is no positive cycle at all. Longest-path potentials u on the finite quotient satisfy u(a+ℓ)≥u(a)+w−μℓ. On the full line F(i)=μi+u(i mod P) is a feasible fractional prefix, and floor(F(i)) is feasible because every required prefix difference is bounded below by an integer. Its differences are binary by capacity. Since μ is rational, this mask repeats with some period divisible by P and has density μ. Thus the quotient loses neither the cost of overlaps nor the existence of an integral optimizing mask. The mask need not be the bad-label set of a wheel trajectory: it attains the quota relaxation only.

This can already outperform cutting at period boundaries. For a quota of one on every two adjacent sites, choosing P=3 and solving each period separately certifies only 1/3, while the cycle of three length-two windows advances six sites and certifies the sharp 1/2.

## Exact wheel-105 quota audit

For every entrance phase, I used the [bare min-plus/bitset frontier](https://github.com/eliottcassidy2000/math/blob/a170c8576699e6c357abe971db164c8cb8e7d849/research/gilbreath-seven-prime-ramp-quota-bound-678.md) to find the first interval forcing k bad labels, for k=1,…,8. An interval includes the entering label and the terminal label. I included the reflected intervals with starting phase −a−(ℓ−1)−2 mod 105, as in the pinned wheel scheduler.

The exact optimum for each of the resulting nested quota banks, expressed in marks per 105 sites, is:
```
largest certified k     1  2  3  4  5  6  7  8
exact periodic price    2  3  3  4  4  4  4  4
```
For k=1 the cycle uses starts 69,16 and lengths 52,53, each with quota one. For k=2, take start 42 length 64 quota two and start 1 length 41 quota one. For k=3, start 16 length 105 quota three. For k≥4, start 57 length 104 quota four, followed by a forward capacity edge of displacement one and weight zero. Binary attaining patterns for the four plateaus are respectively residues {34,87}, {34,69,104}, {26,46,78,104} (k=4 through 7), and {26,45,78,104} (k=8); checking the quotas is just counting these residues with multiplicity in each named interval. Thus requiring four labels in one length-104 window already reaches the known [four-per-ramp eventual rate](https://github.com/eliottcassidy2000/each-problem/commit/51bcd1154778d9fd217353d80824ee73a62198d3) on wheel 105. This says nothing analogous about the long-wheel bottlenecks without their own quota banks and does not imply prime occurrence.

### Reproduction of the finite certificates

Reuse the pinned frontier with `ps=[3,5,7]`, `cap=400` and `depth=7`. For each h=0,…,104 and nonzero earliest extinction t in slot k−1, add the triple (h,t+1,k) and its reflected copy with the start shifted as above. For upper verification, a triple (h,ℓ,k) is passed by a periodic pattern T iff the count of n=0,…,ℓ−1 with (h+n) mod 105 in T is at least k. For lower verification check each stated cycle's triples, count the total displacement and weight, and check the next starting phase equals the previous ending prefix phase. These checks need no floating-point minimum-mean-cycle search.
