# Quadratic Fourier mass: uniform gap below the sharp critical radius

Cyclic 20/223 · 000208. Revisited [polynomial Fourier growth](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex/intro.tex), idea, derived-category notions, existence and mass passages. This is a distinct new session from the previous theta-braid analysis: the result covers every binary quadratic, and characterizes the first sharp gap.

Let f=(-1)^Q with Q quadratic over F_2^n, polar rank r even. Its noisy mass L_ρ=Σ_ξ ρ^|ξ| |hat f(ξ)|, 0<ρ<1, is supported uniformly in absolute value on an affine r-space C, with coefficient magnitude 2^(−r/2). For completeness: squaring each Walsh sum produces a sum over translations h; the inner character sum vanishes unless h belongs to the polar radical, and the remaining linear character sum on the radical is either 0 or |radical|. Its nonzero set is an affine coset of the radical's annihilator.

Choose any r systematic coordinates for C; every word is (x,L_1(x),...,L_{n−r}(x)) with x∈F_2^r, L_i affine Boolean. Let m be the number of nonzero L_i as functions. Then
```
L_ρ ≤ ((1+ρ)/sqrt(2))^r [1 − (ρ/(1+ρ))(1 − ρ^m)] .
```
For m=0 equality holds. For m>0 equality holds precisely when all the nonzero L_i are the same single systematic coordinate (no constant flip). The rank-zero case with m>0 has strict inequality.

Proof. Normalize the systematic sum: x has independent Bernoulli coordinates with π=ρ/(1+ρ)<1/2. Write Z=Σ_i L_i(x); the norm divided by ((1+ρ)/sqrt(2))^r is E ρ^Z. A nonconstant affine function depending on k≥1 coordinates has expectation [1±(1−2π)^k]/2≥π, with equality exactly for an unflipped single coordinate. A constant nonzero L_i has mean1>π. Thus E Z≥mπ. The strictly convex function ρ^z lies below its endpoint chord on [0,m], so ρ^Z≤1−(1−ρ^m)Z/m. Taking expectation proves the bound. For equality all active L_i must have expectation π and Z must take only endpoint values, so they are copies of a single coordinate. Conversely such a support attains the bound. Every r-dimensional binary linear support of even r is realizable as the image of an alternating polar matrix: if G is a full-column-rank generator and J a nondegenerate alternating r×r matrix, take GJG^T; an affine shift is set by the linear part of Q.

## Exact critical radius and runner-up
At ρ*=sqrt(2)−1 the prefactor is 1. The maximum noisy mass is 1 and is attained exactly by affine Fourier supports that are coordinate subspaces through the origin. The smallest nontrivial radius obstruction is the two-bit product. If the support is not coordinate, m≥1 for every systematic chart, and the largest possible mass is at most
1−(ρ*/(1+ρ*))(1−ρ*)=2sqrt(2)−2≈0.828427.
It is attained for n≥3 by Q=x_1x_2+x_2x_3, whose Fourier support has ξ_1=ξ_3 and free ξ_2. More generally exact equality here requires m=1, a single repeated pivot coordinate and all other unused coordinates constantly zero. This is a uniform gap independent of n, not merely a limiting radius. No such runner-up exists for n≤2 (the second value there is ρ*). The rank-zero nonconstant functions have mass ≤ρ*.

**Verification.** Enumerated every quadratic polar graph and linear part on n=1..5, excluding the immaterial constant. 33,866 real-valued Walsh mass evaluations at ρ*. All satisfy the bound and runner-up. Number attaining 1 at n=1..5: 1,5,13,473,2281; number attaining the runner-up: 0,0,12,48,4600. Exact analytic proof above, finite numerical audit not formal Lean.

## Three historical roots
- [Heraclitus's projected quadratic Walsh census](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/heraclitus-erdos-star-arithmetic-all-projected-lines-planes-quadratic-walsh-census.md): a rank strata count is refined by identifying the named systematic support.
- [Hadamard's star arithmetic cyclotomic Walsh chains](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/hadamard-star-arithmetic-cyclotomic-quadratic-walsh-rational-complete-chains.md): weighted spectra distinguish supports even when all nonzero magnitudes are identical.
- [Metagraph-native quadratic Ornstein–Uhlenbeck limit](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/metagraph_native_blue_quadratic_ornstein_uhlenbeck_20261210.md): a finite rank-dependent gap here precedes any limiting noise flow.
In light of Hadamard's prior rank+2 marked parity defect and our earlier theta-braid exact cut norm, repeated named coordinates provide the smallest possible strict loss from the unconstrained coordinate cube. This is not a degree-three theorem, security claim, or proof of Gilbreath.