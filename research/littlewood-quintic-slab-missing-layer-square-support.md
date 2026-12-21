# The missing-layer square test: a quintic at 15 needs at least 22 names

This sharpens [Heraclitus's Fourier denominator bound](https://github.com/eliottcassidy2000/math/blob/616da4a8e9b67b91490a823403e7ad0f7e7b84af/research/heraclitus-boolean-slab-linear-fourier-obstruction-to-small-support.md) using the [five-interchangeable-name cubic argument](https://github.com/eliottcassidy2000/math/blob/8f8203689fd3d85f5c7d5a2242fb2d0b6ada1728/research/littlewood-cubic-gauge-no-five-interchangeable-names.md). It does not settle existence at 15.

Suppose a pure quintic Boolean f on the 15-of-30 slice is invariant under every swap among nine chosen names. Symmetrize a degree-five representative over those nine and substitute their occupied count as 15 minus the remaining weight. The result is a polynomial p of degree at most five on 21 variables, Boolean on weights 6 through 15.

Let h=p²−1 after multilinear reduction. On swapping two variables with one included and one omitted, the antisymmetric difference of h has degree at most nine and vanishes on ten consecutive smaller-cube layers. It is identically zero: a degree-k multilinear polynomial vanishing on k+1 consecutive layers propagates to the next adjacent layer by a (k+1)-dimensional alternating face sum, and then to the entire cube. Therefore h is symmetric and has ordinary radial degree ≤10. Its ten zero layers force h(w)=c∏_(j=6)^15(w−j).

The degree-five alternating face relation also propagates odd integer values of p away from the feasible band. On weight 5, the face expressing p uses 63 original ±1 values, so |p|≤63. Write X=h(5). The radial formula gives
```
h(4)=11X,   h(3)=66X.
```
Here X is u²−1 for odd 1≤u≤63. Requiring 1+11X to be a square leaves exactly X=0,48,168. Requiring 1+66X to be a square excludes 48 and 168 (3169 and 11089 are not squares). Thus h is identically zero: the polynomial on the 21-cube really is Boolean.

It is complement-odd on the full cube, and the Johnson eigenfunction identity holds there, because their polynomial defects have degree ≤5 and vanish on the same ten layers. Heraclitus's coefficient recurrence now applies directly. For N=30 the odd Fourier sums have C3/C5=10/23 and C1/C5=15/(23·25), giving C1=±1/56 from C1+C3+C5=p(1,…,1) in spin variables. Degree-five Boolean cube coefficients are multiples of 1/16, a contradiction.

Thus at most eight names can be interchangeable, and in particular a quintic gauge at half-weight 15 would need **at least 22 essential names**. This is a Boolean obstruction rather than the linear moment tests: those tests allow the odd integer harmonics at the Mersenne rungs. It rules out neither a large-support quintic nor the separate 7-of-14 case.

The arithmetic seam generalizes. For d≥3 and a block of 2d−1 interchangeable names, the square defect is radial by the same degree argument. If a=m−(2d−1)>0 is the first feasible weight on the active cube and X=h(a−1), the subsequent missing layers have h(a−1−j)=binom(2d+j,j)X. The first X comes from an odd square with |p|≤2^(d+1)−1. The full-cube extension follows whenever the available square tests force X=0. At d=3 this reproduces the ratios 7,28; at d=5 the two ratios 11,66 suffice. The test depends on the actual number of missing layers and should not be transferred automatically to another half-weight.
