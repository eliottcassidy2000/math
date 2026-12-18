# A single marked torus controls every fixed bank of mixed smooth centers

The [pure ternary selector law](https://github.com/eliottcassidy2000/math/blob/fdad654b4b1d46b931c5a699fafe09e79135799c/research/pollock-ternary-centre-three-selector-geometric-law.md) finds three possible singletons at a marked center m=3^s. For any fixed list of moving centers
```
m_i = 2^(a_i) 3^(s+b_i),   a_i≥0, b_i∈Z fixed,
```
**all** those three-branch selectors are projections of the **same** three points on a two-dimensional torus, not fresh draws. This gives (i) an exact formula for joint selector coverage, (ii) an unconditional obstruction for every two-center bank of this type, and (iii) a finite interval certificate that would be sufficient for actual seven-term representations from a larger bank. No such uniformly successful bank is asserted here.

## Retain the highest precision and project it

Use the three-pair identity N=6O(m_i)+4m_i Q_i+O(r). For the basic selector require O(r)≡N−6O(m_i) mod 4m_i. Write B_i=2^(a_i+2), D_i=3^(s+b_i+1), B=max_i B_i, D=max_i D_i. At the odd prime, 6O(m_i)≡0 modulo m_i's 3-part, so every test uses the same numerator 2X³+X−3N reduced modulo D_i. Take its three different Hensel branches at highest precision D, with roots x_0,x_1,x_2. Set z_j=(B⁻¹x_j mod D)/D on the unit circle. Exactly z_0+z_1+z_2=0 mod 1.

At the dyadic prime O is a permutation, so fixing N mod B fixes the unique required phase c_i mod B_i. Then the physical singleton coordinate r/(B_i D_i), up to the deterministic fractional shift c_i/(B_i D_i) and choice of period, is exactly
```
frac(L_i z_j + θ_i),  L_i=(B/B_i)(D/D_i),
θ_i=(−c_i B_i⁻¹ mod D_i)/D_i.
```
The moduli in the inverses are the respective odd moduli. This follows by writing r=c_i+B_i y and reducing its numerator root modulo D_i. All L_i are fixed integers, despite the large physical centers. For the target's fixed dyadic residue, take a subsequence in s if needed so each θ_i converges; in fact the limiting choices depend only on s modulo a bounded period because D_i modulo B_i does.

On a window with N/3^(3s) tending uniformly to a fixed positive normalized height and length H with H/3^s→∞, the first two normalized parent coordinates become uniform on the two-torus; the third is their negative sum. This is the same two-root conic stationary argument as in the pure ternary case, using x=Bz instead of b+4v in the p-adic parametrization. B is fixed. The target restriction modulo B leaves the 3-primary parameter uniform asymptotically. There is no use of independence between centers here.

## The exact coverage test and a two-center obstruction

At the chosen limiting height each center gives a physical interval for r, of length at most 18^(1/3)m_i. Divide by B_i D_i=12m_i, and project periodically if needed. Pull the interval back to the parent torus by its L_i and phase θ_i, and let J be the union of the resulting arcs. The exact limiting coverage of the relaxed singleton test is
```
3|J|−3|J|² + area{(x,y)∈J²: −x−y mod 1 ∈ J}.
```
This supplies a concrete overlap calculation for two mixed centers; multiplying their marginal success probabilities would be wrong. More generally, failure has the area integral over the corresponding triple of complements. When |J|<1/2 it is at least (1−|J|)(1−2|J|), since two translates of a complement of measure 1−|J| intersect in measure at least 1−2|J|. Two centers give |J|≤2·18^(1/3)/12<.437 and hence **at least 7.12% failures in the limit**, even before the square constraint, regardless of their relative phases. This bound applies also when both centers are mixed powers of two and three. It is not a statement about banks that grow with s.

## What would suffice for actual pointwise representations

Strengthen the singleton tests by requiring Q_i mod 8 in {1,2,3,5,6}. At each center use the five distinct 2-adic residues of O(r) given by N−6O(m_i)−4m_i q modulo 32m_i, for those q. This changes B_i to 2^(a_i+5), giving five phase translates on the **same** parent torus; the odd root equation is unchanged. Also require
```
ε m_i² < Q_i < (3−ε)(m_i−1)²
```
for a fixed ε>0, shortening the corresponding real arcs. Every permitted Q_i now has 4∤Q_i, is three-square admissible, and tends uniformly to infinity. By the [large-core square-box theorem](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md), it yields seven distinct positive summands for sufficiently large s.

For each target dyadic phase and s phase, form J from these shortened arcs. A finite **sufficient** test for pointwise success is: no triple in the closed complement of J has sum zero on the circle. Because all the actual root triples close exactly, any such certificate would select a valid singleton for *each* target, not just almost all of them. Compactness supplies a positive margin, so the (o(1)) perturbations of endpoints and phases do not destroy the certificate. Conversely, a triple in the **interior** of the complement whose sum is zero yields a positive-density family of chart failures by pairwise torus equidistribution. Boundary-only triples are not decided by the limiting argument.

The sum test is finite: decompose the complement into circular intervals and check sums of three ordinary interval lifts modulo one. This is a local-to-global selection condition on actual physical windows. The [degree-two/three Moore register](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley27_moore_seven_pyramidal_pollock_20261209.md) suggests preserving the closed branch relation; the [near-capacity common-word test](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) suggests retaining a shared physical witness across phase windows. The [two pure axes](https://github.com/eliottcassidy2000/math/blob/9d80fb5fb323189f8b2ea81048567ed264f7f568/research/pollock-two-pure-axes-joint-height-obstruction-and-seven-term-density.md) show why the restricted menus need to be enlarged, while this result says what the enlarged menu must actually check.
