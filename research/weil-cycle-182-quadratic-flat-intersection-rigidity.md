# Constant translated quadratic layers: exact affine-flat sizes and counts

2026-12-23 · cycle 63/223 · 000182. Read [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000182-polynomial-factoring-under-grh/README.md). Inspiration: quadratic structures may defeat naive density-squaring. Independent finite quadratic geometry only; no factorization algorithm, GRH claim, or security application.

Let V=F2^n and Q:V→F2 quadratic with Q(0)=0. B(x,y)=Q(x+y)+Q(x)+Q(y), alternating bilinear, radical R. W=Σ_x (-1)^Q(x). Fix a linear subspace U of dimension t, d=dim(U∩R). For c∈{0,1}, let N_c(U)=#{x: Q(x+u)=c for EVERY u∈U}.

**Exact law.** If U is not totally isotropic for B, or Q is not zero on U∩R, then N_c=0. Otherwise
N_c(U) = [2^(n−t+d)+(-1)^c W]/2.
Divide by 2^t to count distinct affine cosets rather than their points.

Proof. Constant on x+U forces B(x,u)=Q(u) for all u∈U (since Q(x)=c). Hence Q|U must be linear, equivalently B|U=0. The map x→B(x,·)|U has rank t−d, with image all functionals vanishing on U∩R, so the stated compatibility is necessary and sufficient for the linear equations. The solution set has size 2^(n−t+d). For its signed sum use its exact indicator:
1[B(x,u)=Q(u) for all u∈U] = 2^(−t) Σ_(u∈U)(−1)^(B(x,u)+Q(u)).
Summing with factor (-1)^Q(x), each summand becomes Σ_x(-1)^Q(x+u)=W by translation. The signed sum is W. Splitting according to Q(x)=c proves the formula. No probabilistic independence used. A nonzero constant term can simply be absorbed into c.

## Nondegenerate geometry
If n=2m and B nonsingular, W=ε·2^m with ε=±1. This follows from W²=Σ_uΣ_x(-1)^(Q(x)+Q(x+u))=2^(2m): only u=0 contributes. Any admissible U has dimension ≤m. For t=m, each Lagrangian direction has exactly ONE constant coset, all in the same quadratic level c with (-1)^c=ε. The opposite level has none; its maximum affine dimension is m−1, and exactly one constant coset for EVERY isotropic direction of dimension m−1. In particular:
- number of maximal dimension-m constant cosets in preferred level = L_m=∏_{i=1}^m(2^i+1);
- number of maximal dimension-(m−1) constant cosets in other level = L_m(2^m−1)/3.
First count by counting pairs (Lagrangian, nonzero vector therein): each nonzero vector v has L_(m−1) choices of Lagrangian through it, from v⊥/v. Hence L_m(2^m−1)=(2^(2m)−1)L_(m−1). Second count pairs of a Lagrangian and a hyperplane inside it. Each isotropic (m−1)-subspace extends to exactly three Lagrangians via a two-dimensional symplectic quotient.

For n=6, the two levels of a nondegenerate quadratic have sizes 36 and 28. The 36-point level has 135 affine three-flats; the 28-point level has 315 affine two-flats and no three-flat. Any two distinct level-identical directions need not yield independent density squaring: subspace obstruction is exactly isotropy plus radical compatibility. Counts do not identify unlabeled tournament classes.

## Replay
For every zero-constant Boolean quadratic in n=1,2,3,4, enumerate all subspaces by extending a span with one vector outside it. For each U and c, enumerate x and check Q(x+u)=c for every u, compare to formula using radical, isotropy, and W. 139,352 (Q,U,c) cases, 2,212,176 candidate x tests, exact agreement.

## Archive joins
- [Shannon's tournament quadratic carry ranks](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-crypto-notes-198-tournament-quadratic-carry-bias-ranks.md): the size-five score fiber has dimension six and nondegenerate carry polar form, so the affine-flat 135/315 law applies to that *labeled binary score fiber*, swapping levels if affine correction changes ε. No A000568 isomorphism assertion.
- [Coset-compressed Fourier alignment](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto148-quadratic-fourier-coset-alignment.md): exact phase retention depends on polar rank, not just compression dimension. Here full subspace translate intersection is controlled by radical compatibility and W instead.
- [Heraclitus Pascal–Walsh slab](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-pascal-walsh-one-flip-slab-frame-and-fourth-moments.md): 16-point binary geometry has a six-point complement and ten-point preferred level whenever it is a nondegenerate quadratic. The theorem yields 15 two-flats in the ten-point level and 15 one-flats in the six-point level. This applies to quadratic levels, not automatically to every repaired covariance construction.
- [Ramanujan fourth switching moment](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_switching_fourth_moment_deterministic_critical_clock_20261211.md): equal leading rate can hide exact distinct seam prefactors; here mean bias W alone does not tell whether a requested U is compatible, despite the exact formula once compatibility holds.

No polynomial factorization complexity theorem, prime distribution result, or extractor claim.
