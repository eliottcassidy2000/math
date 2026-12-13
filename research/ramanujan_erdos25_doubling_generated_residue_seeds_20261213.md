# Erdős #25: one doubling-map seed can generate a full-density sieve

**Restricted constructive family, not the unrestricted theorem.** For any increasing sequence of positive moduli m_i with diverging reciprocal sum, give row i the residue
```
a_i(theta) = floor(m_i · {2^i theta}).
```
For Lebesgue-almost every theta, the forbidden union has natural and logarithmic density one, for **every** choice of finite rule-specific activation thresholds. The eligible seeds form a full-measure set containing a dense G-delta; every open interval contains a computable eligible seed if the moduli are computable. No sparsity, private tags, or coprimality of the moduli is required. If the reciprocal sum converges, the usual summable-modulus estimate gives the Haar limit for every seed under size activation; that is the classical easy case.

This is a deterministic parameter family, not an assumption that a supplied sequence of residues is random. It follows the dynamical shrinking-target mechanism of [Philipp's 1967 paper](https://msp.org/pjm/1967/20-1/pjm-v20-n1-p12-p.pdf), with an elementary variance bound that also controls finite-prefix Haar survivor mass. Compare the actual [Erdős #25 formulation and current reduction](https://www.ulam.ai/research/erdos25.pdf).

## Finite-prefix estimate

Fix a profinite x and let I_i be the interval [r_i/m_i,(r_i+1)/m_i), where r_i is x reduced modulo m_i. As theta varies, row i hits x exactly when T^i theta lies in I_i, with T(t)={2t}. For i<j, by invariance of the uniform measure the joint-hit probability is the length of I_i intersected with (T^(j-i))^(-1)I_j. On each full grid cell of width 2^(i-j), the intersection fraction is exactly |I_j|. At most two incomplete cells remain; each has error ≤2^(i-j)|I_j|. Consequently
```
|Cov(hit_i,hit_j)| ≤ 2 · 2^(i-j) / m_j.
```
Writing S_K=Σ_(i≤K) 1/m_i, the number of hits in the first K rows has expectation S_K and variance ≤5 S_K, uniformly in x. Chebyshev gives probability ≤5/S_K of no hit. Integrating x over profinite Haar measure shows that the expected Haar survivor mass B_K(theta) of the first K rows is ≤5/S_K.

As K increases, B_K decreases. Its limit therefore vanishes almost surely. For each such theta, a finite prefix with Haar survivor mass η is eventually periodic with arithmetic survivor density η, whatever the finite activation marks. The infinite sieve's upper survivor density is bounded by each such η, hence is zero. This conclusion is uniform over clock choices in the sense that the same theta works for every choice (not a uniform finite cutoff in all clock schedules).

The variance bound also supplies an almost-sure finite-prefix rate. For each j choose the first K_j with S_(K_j)≥2^j. Markov implies
```
P(B_(K_j) > (j+1)^(1+delta) / 2^j) ≤ 5 / (j+1)^(1+delta),       delta>0.
```
Borel–Cantelli and monotonicity yield B_K = O_theta,delta((1+log S_K)^(1+delta)/S_K) once S_K≥2. For integers up to X one may use any K and pay the additional explicit (lcm(m_1,...,m_K)+max_{i≤K} T_i)/X for periodic boundary and activation; no unconditional efficient period bound is claimed.

## An effective dense construction, not just almost sure existence

A finite prefix residue list is constant outside a finite set of rational endpoints on an open partition of [0,1). For each j the union of the open cells, over all finite prefixes, with B_K<2^(-j) is open and has full measure (the ignored set of cell endpoints is countable). It is therefore dense. If the moduli are computable each such open union is effectively enumerable: list the rational endpoints for each prefix, compute its exact union of residues modulo the lcm, and retain the qualifying open cells. Starting in any given nonempty rational open interval, choose nested rational **closed** intervals lying in these open sets in succession, with positive lengths and diameters at most 2^(-j). Finite search at each stage terminates by density; the unique limit is computable and has B_K→0. The construction needs no effective rate of reciprocal divergence. A single seed can likewise serve any fixed countable list of modulus families almost surely; the nested construction remains effective for a uniformly computable enumerated list promised to diverge one family at a time.

There are exceptional seeds: take m_i=2i and theta=0. All forbidden residues are then zero, and all odd integers survive. This shows why the parameter theorem cannot be silently applied to an adversarial residue assignment.

## Replay and archive interface

Exactly checked 15,125 cross-intersections of interval bins of moduli 1…10 and five lag lengths against the grid estimate. Use the common denominator m_i m_j 2^lag and count overlaps with the full inverse-image bins. The proof is uniform in all interval positions, not a statistical check.

The [older affine anchors](https://github.com/eliottcassidy2000/math/blob/db9559f80627998d27f08c4dc13f561fa4b0321c/05-knowledge/results/erdos25_affine_anchor_clock_stability_erdos_20261210.md) buy clock stability through multiplicative rays. The [new canonical startup split](https://github.com/eliottcassidy2000/math/blob/ff5654f0c8dfbb98e7b8fe1a3732f83857c8aaaa/research/erdos25_startup_residual_is_canonical_modulo_density_zero_20261213.md) isolates what any deterministic proof must still bound. Here the startup residual is naturally null for ordinary seeds because the repeat part already has Haar mass one; no general bound on the residual is obtained. The testable next step is to identify explicit deterministic phase criteria weaker than the full-measure construction, especially when the forbidden Haar mass is strictly between zero and one.
