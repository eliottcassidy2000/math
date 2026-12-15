# Gaussian fluctuations for uniform Gilbreath chamber rank defect

The [first-return mean](./gilbreath_uniform_chamber_first_return_rank_defect_all_depths_20261215.md) counts each named edge once if it has a later match. The [all-depth concentration note](./gilbreath_uniform_chamber_all_depth_rank_defect_renewal_and_concentration_20261215.md) uses long-return truncation. Here the same local decomposition gives an exact variance scale and a nondegenerate central limit theorem. This is for independent fair fold-signs and generic values inside the resulting strict chamber, **not** for primes.

Let D_N be total generic threshold-sweep rank defect over the full triangle starting at N entries, and let A_N=N(N+1)/2 be the number of row-sites. Then for an absolutely convergent covariance constant σ²,
```
Var(D_N)/A_N → σ²,       σ² ≥ 25/64,
(D_N−E D_N)/sqrt(A_N) ⇒ Normal(0,σ²).
```
Thus the fluctuation scale is linear in N. A single long actual consecutive-prime collision does not imply this random sign measure.

## Stationary local scores, and summable truncation

Put independent fair signs at every lattice site (t,i)∈Z² to extend the triangular sign array. For g=2^a≥2, let I_g(t,i) indicate that the g-gap edge there has some later same-support structural return to a smaller dyadic gap. Its decision lies within the finite shifted sign triangle of lengths g,g−1,…,2. Its probability P_g is the total first-return mass, bounded by b(2^popcount(q)) multiplied over g/2≤q<g in the [chamber recurrence](./nemenyi_gilbreath_threshold_uniform_chamber_exact_counts_20261215.md). In particular P_g≤2^(−g(a+1)/8). Define the stationary score X(t,i)=Σ_g I_g(t,i).

Each pair of g,h indicators is independent once their sign support boxes are disjoint. A translated h-box can overlap the g-box at only O((g+h)^2) displacements. At any displacement the absolute covariance is at most sqrt(P_g P_h) by Cauchy–Schwarz. Thus the covariance function of X is absolutely summable; its sum is σ². For a growing triangle the fraction of sites whose translate by a fixed displacement is also in the triangle tends to one, so dominated convergence gives variance/A_N→σ² for the full stationary score sum.

To compare it with D_N, at each g the only discarded or truncated scores lie within O(g) of an edge of the sign triangle. There are O(Ng) such sites, and the difference score is a 0–1 variable bounded by I_g. For this g its centered sum over boundary sites has variance O(Ng³P_g), since each site can depend on only O(g²) other sites. Minkowski and Σ g^(3/2)sqrt(P_g)<∞ give an O(sqrt N) centered L² error after summing over g. These are covariance bounds for the same bank of signs and do not presume disjoint named supports.

For a cutoff G, the truncated stationary field is bounded with a fixed dependence range. A block proof of the CLT uses squares of side floor(N^(1/4)), separated by corridors wider than twice the dependence range. The square sums are independent; the corridors and triangle fringe have o(N²) sites and variance o(N²). Each centered block is O_G(sqrt N), so Lindeberg holds at normalization sqrt(A_N). The covariance sum for this field converges to σ² as G→∞. Moreover the centered omitted tail has L² norm at most O(N)Σ_(g>G) g sqrt(P_g) by the same overlap bound for each g. This tends to zero after normalization, uniformly in N. The fixed-range CLT followed by G→∞ proves the asserted limit (and the boundary error does not affect it).

## A specific sign pair prevents zero variance

For a pair of adjacent signs on the same sign row, use their product as a Walsh character. Distinct marked pairs give orthogonal unit-norm characters. At a site a fixed distance from the triangle boundary, the pair's coefficient in the centered full-triangle sum receives these contributions from g=2 and g=4:
```
g=2: (−2)/4                       = −1/2,
g=4: (−56−8−56−8−8+8)/512         = −1/4.
```
For reproducibility the g=4 numerators are the six sums over the 512 sign masks on lengths (4,3,2), in row order. Start with w=(−1,0,0,0,1), run the signed prefix-sum recurrence, and add the selected adjacent sign product once if either a gap-two or gap-one first return occurs. There are 72 such masks (the union, not the sum of the two events). The g=2 event is opposite adjacent signs. Each place the sign pair can occupy in a finite decision triangle gives exactly one translated score, so the displayed coefficient is −3/4. Any signs in g≥8 scores can contribute in absolute value at most
```
Σ_(g≥8 dyadic) [g(g−1)/2] P_g  < 1/8.
```
For g=8 use P_8=25/8192+203/1048576+5351/134217728. For g=16 use b(2)b(4)^3 b(8)^3 b(16), with b(m)=2^−m binomial(m,floor(m/2)). For g≥32 use the exponential bound above. The coefficients of truncated boundary decisions are bounded by the same probabilities, and ignoring the O(N) sign pairs within fixed distance of the boundary loses no limiting proportion. Thus all remaining pairs have Fourier coefficient magnitude at least 5/8. Orthogonality gives the lower bound 25/64 for the limiting variance.

The [address-versus-bit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/scattered-reads-can-overlap-borrow-holes.md) and [four-zero translation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) retain overlap marks; here adjacent sign pairs are the marks that survive in the covariance. The [actual four-way prime witness](./weil_gilbreath_actual_seven_fold_four_way_threshold_collision_20261215.md) and [problem card](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) are distinct from this random chamber theorem.
