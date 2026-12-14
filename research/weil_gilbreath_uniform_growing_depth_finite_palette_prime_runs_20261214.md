# A growing-depth upper tail for bounded palettes in actual prime differences

Let L=log X and k=floor(L^theta), where 0<theta<1 is fixed. Use the half-gaps between actual consecutive odd primes as row zero and iterate adjacent absolute differences. At depth d consider k consecutive cells beginning at the position indexed by a starting prime P in [X,2X]. The depth and the allowed palette A of nonnegative **integer** heights may depend on X, but A is fixed before choosing the start. Assume
```
max A ≤ exp(C k log L),          C fixed,
b_X = (d log 2 + log |A|)/log L ≤ 1−theta−delta,    delta fixed and positive.
```
Then there are at most
```
X exp( − [ (1−theta−b_X−o(1))/(d+1) ] k log L )
```
actual starts whose k depth-d cells all belong to A. The error is uniform in the indicated depth and height ranges. No cap on the actual input gaps is required. In particular d can grow on the log log X scale. The result is about a bounded palette in an interior row, not a bound on the maximum run or on the prime-2 wall. [Shannon’s parallel inverse-row result](https://github.com/eliottcassidy2000/math/blob/3ff349aac27af9a79e7c3214ae62c541b53ceeb5/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md) establishes a two-valued shallow case, including a varying second value; the estimate here retains a growing palette size jointly with depth and gives the explicit exponent for a prescribed palette.

### Arithmetic progressions of heights

Take A={a∈[0,H]∩Z : a≡r mod q}. Then |A|≤1+H/q. The theorem applies uniformly in the odd modulus and residue, or to parity with q=2, provided the stated palette-size bound holds. It gives control of runs of divisibility whose exact heights can vary: for example, with theta=1/3, d≤(log L)/4, and H/q≤L^(1/4), the entropy margin exceeds 0.24 for large X. It does not bound runs of unrestricted parity or divisibility, which may use too many integer heights. A polynomial-in-L union of independently specified palettes incurs only a negligible prefactor.

### Exact parameter count and height control

Expose d initial half-gaps. At each subsequent gap exposure, its contribution to the new depth-d cell is obtained by passing its value through d maps x↦|x−u_j|, where the u_j are the old right-edge entries computed without the new gap. This follows by extending the triangle along its right boundary. For a specified output a there are at most 2^d inverse branches, since each map has at most two integer preimages. Hence after the d initial gaps, each new depth cell yields at most 2^d |A| possibilities; no assumption about the sign sheets being independent is needed.

If M is the maximum half-gap already exposed and H=max A, then all u_j≤M (absolute differences of nonnegative numbers ≤M stay ≤M), so the next gap is at most H+dM. Thus for first d half-gaps at most G the k+d input half-gaps and their offsets have logarithms O(k log L), uniformly: use log(H+G+1)+k log(d+2), and d=O(log L). There are at most G^d(2^d |A|)^k distinct candidate tuples, with k+d+1 prime labels each. This includes every necessary tuple, even though many candidate inverse branches are inadmissible.

### Uniform sieve and the uncapped initial gaps

Use the [short even Bonferroni sieve](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) with z=L³, even r near 40k log L, and y=exp(L/(10r)). There are k+O(log L) labels. The discriminant of their distinct offsets has logarithm O(k³ log L); as before, pair collisions increase the log of the wheel density by at most log D/(z log z)=o(k). The reciprocal-prime sum from z to y is (1−theta)log L−O(log log L). The error from truncation and from counting the CRT intersections remains as in that proof: for a fixed tuple the count is at most
```
X exp(−[(1−theta)log L−O(log log L)]k) + X^(1/10+o(1)).
```
All implied constants can be chosen uniformly in the specified palette, and all sieving primes are below X.

If d>0, starts with some initial half-gap >G contribute O(d·2^d X/G+d). Indeed for any fixed index within the first d gaps, the shifted prime launches are distinct and at most 2^(d+1)X by Bertrand's postulate; their first-gap intervals are disjoint up to the single crossing interval. Sum over the d indices. Set log G=(1−theta−b_X−epsilon_L)k log L/(d+1), with epsilon_L a sufficiently large constant times (log log L)/log L. Multiplying the sieve count by the tuple menu gives the asserted exponent, since the margin from epsilon_L absorbs the harmonic-sum error and log(d·2^d)=O(log L) is negligible relative to log G. The cumulative CRT-error term is X^(1/10+o(1)), also negligible. If d=0 there are no initial gap choices or large-gap exceptions, and the tuple bound gives the formula directly.

Three archived mechanisms meet here: the [fixed-depth actual height sieve](https://github.com/eliottcassidy2000/math/blob/main/research/weil_gilbreath_actual_fixed_depth_exact_height_periodic_run_sieve_20261214.md) supplied newest-gap inversion at fixed depth; the [near-logarithmic cold-run sieve](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) supplied uniform short inclusion–exclusion; and the [transverse residue sidecars](https://github.com/eliottcassidy2000/math/blob/023ffd60f74f8e53957df9d87e424f863c1a3927/07-reflections/transverse-residue-sidecars-across-lrc-factorial-jacobian-and-dirichlet-frontiers-codex-20260816.md) give the contrasting reason to retain a height budget rather than treating modular outputs as a finite integer alphabet.
