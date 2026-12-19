# A uniform incidence bound gives tight charts for all competitive frames

For N distinct primitive integral projective directions, choose one representative per sign and set D(v,w)=|det(v,w)|. Write the normalized energy
```
E_N = N^(-2) Σ_(v≠w) log(D(v,w)/N).
```
This differs by (log N)/N from the coefficient 2 log(P)/N²−log N. The [outlier criterion](./weil-projective-determinant-tightness-allows-outliers.md) and [moving chart result](./cauchy-projective-determinant-moving-chart-compactness.md) suggest a tight core should be enough. In fact **every sequence with E_N bounded above has tight probability measures in suitable real determinant-one charts after scaling by √N**. Real, not integral, is essential. The only remaining global optimization is the infimum of the fixed integral strip problems over finite widths.

## Small determinants in all frames

For integer K≥1, the ordered pairs with D≤K are incidences between the N points and the 2NK lines det(v,z)=k (one line for each v and each signed 1≤|k|≤K). The lines are all distinct: the direction of a line identifies the projective v, and the intercept then identifies k. The [Szemerédi–Trotter theorem](https://doi.org/10.1007/BF02579194) bounds the number by O(N^(4/3)K^(2/3)+NK+N). For 1≤K≤N this is O(N^(4/3)K^(2/3)). For δ<1/N there are no such pairs. Thus uniformly in N and the frame,
```
N^(-2) #{(v,w): v≠w, D(v,w)/N ≤ δ} = O(δ^(2/3)),  0<δ≤1.
```
Integrating over δ=e^(−t) gives a uniform bound on the negative part of E_N and uniform integrability of that part. More precisely, removing any ηN vertices loses at most O(η(1+log(1/η))) of negative energy: at each level use the smaller of O(η) and O(e^(−2t/3)).

**Sharper parallel observation (Gauss and Weil).** [Charge each unordered pair to its longer endpoint](https://github.com/eliottcassidy2000/math/blob/818b94eac7ad7c567b6b39febd948c8ade8665c2/research/weil-projective-determinant-universal-tail-and-large-bulk-chart.md). On each signed determinant line through the shorter-vector disk the chord length is at most twice the length of the longer primitive vector, which is exactly the spacing of integral sites on that line. At most three sites fit. This improves the incidence estimate to O(δN²) and the truncation-tail bound accordingly; the rest of the reduction is unchanged. The [parallel compactness proof](https://github.com/eliottcassidy2000/math/blob/5daf9d8fd0e182d888b9656ccb64092ac10459a7/research/absolute-shtuka-projective-global-compactness-cusp-reduction.md) reaches the same thin alternative by this sharper route.

## Select two actual columns

The average positive log cost is bounded because E_N is bounded above and its negative part is absolutely bounded. Keep the vertices whose positive log row sum is O(N), choosing an absolute constant (depending on the initial bound on E_N) so at least 3N/4 remain. There is a pair a,b of these vertices with cN≤D(a,b)≤CN: choose c small by the incidence bound, C large by Markov's inequality on log-positive costs. Constants can be chosen so the exceptional pairs total fewer than the ordered pairs inside the retained set.

Use determinant-one real coordinates that send a,b to axis vectors of lengths √D(a,b), choosing the axis signs to match det(a,b). After scale √N, each coordinate of v, up to sign, is det(a,v)/(√(D(a,b)N)) or det(b,v)/(√(D(a,b)N)). The two marked positive log row sums show that only O(N/log R) points lie outside radius R for large R, with one chart per frame for every R. In particular neither a maximum-determinant assumption nor a deletion selected separately for each radius is required.

## Thick vs thin in that same chart

Let Λ_N be the normalized image of Z² in this chart, of covolume 1/N. If λ_N is the shortest-vector length, choose its primitive vector as one basis vector and reduce the other along that vector. The parallel-row spacing is d_N=1/(Nλ_N), and the reduced second vector has perpendicular coordinate d_N and parallel coordinate of magnitude ≤λ_N/2. Standard planar lattice area bounds give λ_N=O(N^(-1/2)). A subsequence with d_N→∞ is impossible: every fixed centered disk would eventually intersect only the central lattice row, which has one projective primitive direction. This contradicts tightness.

* If d_N→0 along a subsequence, the basis mesh tends to zero. Symmetrize the representatives by ± with half mass each. The empirical weak limit has total mass 1 and planar density at most 1/(2ζ(2)). Indeed for any fixed finite prime set, tile by cells of the corresponding fixed-index sublattice and count only residue classes not divisible by those primes; the mesh tends to zero and its finite density is the product of (1−p^(−2)). Let the prime set grow. Boundary approximation on boxes gives the cap for the weak limit. The determinant is unchanged under the real chart except for division by N. For weak convergence pass first to bounded continuous two-sided truncations of log|det|, assigning a finite value on the diagonal; diagonal mass is O(1/N). Then remove the negative cutoff using the uniform incidence bound and the upper cutoff by monotone convergence for the positive part. This gives a liminf at least the energy of the limit, hence at least log(π/6)−1 by the [continuum density comparison](./absolute-shtuka-projective-continuum-disk-optimality.md). That comparison extends from compact supports by truncating mass, renormalizing its density cap and taking limits (if the positive log part is infinite the lower bound is automatic; the negative tail is uniformly integrable by the incidence estimate in the weak limit, or by the continuum comparison).
* If d_N stays bounded below, for every η>0 a centered disk with ≥(1−η)N directions uses a bounded number of integer rows in the shortest-vector basis. This really is an integral unimodular chart before the real change of coordinates. The [fixed-strip variational bound](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md) applies to this core, with some width H(η) independent of N. The same anchor charts serve for each η. Restoring the discarded directions costs at worst O(η(1+log(1/η))) in negative energy. If the retained fraction is s, writing the core energy at size sN rather than N contributes a term s²log s and an O(log N/N) error, both harmless as η→0.

Consequently if c_H is the exact coefficient from the width-H variational problem, the unrestricted optimum coefficient has a limit, and it equals
```
min{ log(π/6)−1, inf_(H≥1) c_H }.
```
Upper bounds come from the actual half-disk and actual fixed-strip constructions. For lower bounds take any subsequence of minimizers tending to the liminf and extract a thick or thin subsequence as above. The c_H are uniformly bounded below by the incidence estimate. This establishes compactness up to a precise arithmetic thin alternative; it does not evaluate the infimum of the strip coefficients or establish the source height axiom.
