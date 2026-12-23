# Exact bounded pentagon correlation frontier beyond pairwise Cauchy–Schwarz

2026-12-23 weil. Cyclic rotation 5/223, [source 124](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000124-ot-or-bob-estimates-alice) README and full introduction/threshold TeX read. The source identifies conditional-independent signs with Gram correlations of conditional means. We isolate a five-variable probability/box-quadratic problem, no cryptographic attack or construction, no full source audit or Lean build.

## Problem and sharp lower envelope
Let X_i∈{−1,1}, i mod5, conditionally independent given T. Put x_i=E[X_i|T]∈[−1,1], assume E[x_i²]=a all i. Let N=Σx_i², E=Σx_ix_(i+1). Adjacent correlation average is E[E]/5, and E[N]=5a. All realizations of x∈[-1,1]^5 are attainable as latent means by sampling independent signs with probabilities (1+x_i)/2. Symmetrizing the latent vectors by cyclic shifts and common sign makes the five second moments equal and the signs marginally fair without changing energy or norm.

Write c=cos(π/5), h=1/√2. The support function of the lower convex envelope is exactly
```
F(λ) = min_{x∈[-1,1]^5}(E+λN)
 0                         λ≥c
 −1+2λ−1/(2λ)             h≤λ≤c
 −2+3λ−1/(2λ+1)           1/2≤λ≤h
 −3+4λ                     0≤λ≤1/2 .
```
Hence the sharp smallest total correlation at mean norm M=5a∈[0,5] is the following (not just a lower bound):
```
M0 = 2+1/(2c²) = 5−√5
M1 = 3
M2 = 3+2/(1+√2)²
M3 = 7/2
M4 = 4

f(M) =
 −c M                                  0≤M≤M0
 −1−√(2(M−2))                         M0≤M≤M1
 −1+h−h M                             M1≤M≤M2
 −2−2√((M−3)/2)+(M−3)/2               M2≤M≤M3
 −1−M/2                               M3≤M≤M4
 −3                                    M4≤M≤5.
```
The phase boundaries are at a=(1−1/√5), 3/5, (9−4√2)/5, 7/10, 4/5. The first endpoint is the degree-two Moore pentagon's *golden* cosine; the second is a square-root-two threshold. Pairwise Cauchy–Schwarz and an unrestricted PSD Gram matrix would only yield −cM, which ceases to be attainable past M0. The additional bounded latent-mean constraint is real.

## Proof of F
For λ≥c the circulant quadratic has smallest eigenvalue λ−c≥0. For 1/2<λ<c, any minimum must have at least two coordinates saturated at ±1: without saturated coordinates the quadratic is indefinite, and with exactly one saturated coordinate the interior is a four-vertex path whose smallest eigenvalue is again λ−c<0. A restriction to free coordinates must have PSD Hessian. At nonboundary λ the following cases exhaust faces.

Two saturated adjacent coordinates: the three free coordinates are a path, requiring λ≥h=cos(π/4). Same signs yield x2=x4=−λ/(2λ²−1) up to overall sign, outside box for λ<c<1. Opposite signs yield representative (1,−1,t,0,−t), t=1/(2λ). Its value is F1=−1+2λ−1/(2λ). Two nonadjacent saturated coordinates: the common free neighbor forces magnitude 1/λ if saturated signs agree; if opposite, the remaining adjacent free pair must have opposite values of magnitude 1/(2λ−1). Both violate strict interior for λ<1.

Three saturated: if free pair nonadjacent, each free coordinate has two saturated neighbors, so must have opposite neighbors and value zero. Energy at least −1, value at least −1+3λ>0. If free pair adjacent, three saturated coordinates are a path. Opposite endpoint signs force opposite free values of magnitude 1/(2λ−1)>1. Equal endpoint signs give equal free values of magnitude u=1/(2λ+1), opposite to endpoints. Minimize the two inner saturated edges by alternating the saturated signs: (1,−1,1,−u,−u). Value F2=−2+3λ−1/(2λ+1).

Four saturated: last free coordinate must be zero (opposite neighbor signs, otherwise magnitude 1/λ). Value ≥−3+4λ. All five saturated value ≥−3+5λ. Compare F2−F1=(2λ−1)(2λ²−1)/(2λ(2λ+1)), when both candidates exist. Four-saturated minus F2 equals λ(2λ−1)/(2λ+1)≥0; minus F1 equals (2λ−1)²/(2λ)≥0. Therefore F1 wins above h and F2 below. Continuity handles h,c,1/2. The unconstrained energy alone is ≥−3 because multi-affine E attains its minimum on a cube vertex and an odd cycle needs a same-sign edge. At λ=0 the value −3 is attained at norm4, e.g. (1,−1,1,−1,0). Interpolating the inequalities at λ=0 and λ=.5 gives E+λN≥−3+4λ throughout [0,.5], with equality at that same vector.

For f, the supporting lines give f(M)≥sup_{λ≥0}(F(λ)−λM). All intervals are attained: scale the lowest-eigenvector (1,−1,1/(2c),0,−1/(2c)) to cover [0,M0]; use F1 vectors for [M0,M1]; mix the two minimizers at h to traverse [M1,M2]; use F2 vectors for [M2,M3]; mix with (1,−1,1,−1,0) at λ=.5 to cover [M3,M4]. Vary the last coordinate of the latter vector to norm5 without changing energy because its two neighbors have opposite signs. Random cyclic rotations make each coordinate second moment M/5. This proves sharpness without treating the correlations as independent.

For general odd cycle n, the PSD energy bound −cos(π/n)M and plateau −n+2 remain true. The first bound is sharp exactly up through M=n/(2cos²(π/(2n))) because equality requires the bottom two-dimensional sinusoid eigenspace; among phases the smallest possible largest absolute sine/cosine is cos(π/(2n)). Cyclic symmetrization achieves equal second moments. The terminal plateau is attainable for n−1≤M≤n using an alternating block of n−1 saturated signs plus one free coordinate between opposite neighbors. The pentagon calculation above resolves the intermediate regime for n=5, not all n. In the triangle the two regimes meet at M=2 and f(M)=max(−M/2,−1).

Checks: 3111696 grid/λ comparisons (x0=1, all four remaining coordinates in increments of .1, 16 λ values) agree; proof is analytic, grid not needed for validity.

## Three archive connections and one peer
* [Sharp tournament cross-correlation Gram shell](https://github.com/eliottcassidy2000/math/commit/d41d99156db952e0763f971f352337d9a1e3f29d): unrestricted matrix spectral feasibility differs from a box-constrained conditional-mean realization.
* [Golden pentagon gluing obstruction](https://github.com/eliottcassidy2000/math/commit/fd4c18bc7903d3f2c19c83aa3542017d72bc9cf3): golden spectrum by itself does not provide a Moore lattice; here the actual saturated-coordinate phase follows from physical coordinate bounds.
* [Odd-cycle defect polynomial for path covers](https://github.com/eliottcassidy2000/math/commit/89a2da52d91b0ee27f83672d47683e0c75f8fbfe) prices correlated rather than independent paths. Here pairwise feasible correlations share an odd-cycle resource, so exact pentagonal coupling matters.
* Peer [fractional-perfect-matching graph and odd-cycle conditional mass bounds](https://github.com/eliottcassidy2000/math/commit/72d5d1cbbcf32fa5907a958fc25e886d66af8420) retains named edges. It motivates this exact odd-cycle correlation envelope rather than applying single-pair bounds separately. Distinct models; no unconditional Gilbreath or Moore-57 result.
