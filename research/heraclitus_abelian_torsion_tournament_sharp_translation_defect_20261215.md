# Torsion tournaments: the exact price of breaking translation symmetry

Start with an even finite abelian group G of order N, its marked involution subgroup H=G[2] of size h, and any translation-invariant orientation of the edges with differences outside H. The unoriented edges form complete graphs on the H-cosets. Complete them to a tournament T without changing any old arc. For a translation g let D_T(g) count unordered edges on which its orientation differs from that of T translated by g.

**Theorem.** The least possible value of max_g D_T(g) over all such completions is exactly Nh/4. The original partial tournament has 2^((N−h)/2) choices with labels fixed. For G=C₂×C₈, there are 64 partial orientations, and every one has optimal translation discrepancy 16. For odd G there are no missing differences and the analogous optimum is zero.

## Lower certificate: average only the marked involutions

For each nonzero e∈H write f_e(x)=+1 if x→x+e, −1 otherwise. Then f_e(x+e)=−f_e(x). Every old edge is preserved under every translation. For C_e(g)=Σ_x f_e(x)f_e(x+g), each reversed unordered missing edge has two representatives, so
```
D_T(g) = (1/4) Σ_{0≠e∈H} [N − C_e(g)].
```
The sum of C_e(g) over g∈H is zero, by pairing g with g+e. Since D_T(0)=0, the average over the h−1 nonzero translations in H is exactly Nh/4. This certifies the lower bound for all completions, and every optimal completion must have equality on each nonzero element of H. Merely averaging over G would generally be weaker.

## Attainment: Hall matching, then a factored correlation

Write G as a product of r even cyclic factors of orders d_i and an odd-order factor. Here h=2^r. Encode each involution e by the binary vector recording which even factors translate by their half-period. The bipartite graph of nonzero binary e and s with dot product e·s=1 is balanced and regular of degree 2^(r−1), so it has a perfect matching e↦s(e). For r=3 this is exactly the point-line **nonincidence** graph of the Fano plane, with e encoding a line by its orthogonal kernel.

Let ε_i be the sign wave +1 on the first half of cyclic factor i, −1 on the second. Choose
```
f_e(x)=∏_{i:s(e)_i=1} ε_i(x_i).
```
The matching guarantees the needed antisymmetry under shift by e. Let α_i(g_i) be the normalized autocorrelation of ε_i, so α_i∈[−1,1]. Independence of product coordinates gives C_e(g)/N=∏_{i:s(e)_i=1}α_i(g_i). Since every nonempty index mask is used once, summing is exactly the expansion of a product:
```
D_T(g) = (N/4)[ h − ∏_i(1+α_i(g_i)) ] ≤ Nh/4.
```
With half-circle waves α_i(k)=1−4 min(k,d_i−k)/d_i. Equality is attained precisely when at least one g_i is its factor's half-period in this construction. In C₂×C₈ the profile, in coordinates (a,k), is 4 min(k,8−k) when a=0 and 16 when a=1. The argument does not impose symmetry on the three missing matchings separately and then take whichever orientations result: Hall aligns them on one basis, and the single product controls every translation.

## Actual elliptic-curve fixture and the 64 count

Take the first [Connell–Dujella curve and torsion table](https://web.math.pmf.unizg.hr/~duje/tors/z2z8.html). On the given Weierstrass model, exact rational addition verifies that A=(−4581539664,2290769832) and B=(−1236230160,203972501847720) generate a 16-point subgroup with orders two and eight, with A distinct from 4B. One convenient check is 4B=(2346026160,−1173013080). The replay uses X=4x and Y=4(2y+x) so the equation is Y²=X³+X²+16a₄X+64a₆, and verifies all sixteen distinct sums. The geometric data used here are the elliptic group law and its marked torsion subgroup, not a rank or isogeny assertion.

In general the N−h allowable nonzero differences form (N−h)/2 inverse pairs; a translation-invariant partial orientation chooses one sign per pair. This gives the six independent bits for C₂×C₈. It is a new six-coordinate carrier for 64, not a proof that these coordinates are the same as those in the [earlier tournament/tiling cubes](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/research/two-64-cubes-paley-27-cubic-discriminant.md). On this carrier each of the three missing matchings has eight undirected edges. The [replay](https://github.com/eliottcassidy2000/math/blob/1843f67f3d4424f0031bc77cd68b792438f7f3f4/04-computation/heraclitus_abelian_torsion_tournament_translation_defect_replay.js) checks all 2^21 assignments after quotienting by independent reversal of each missing matching, a free symmetry of the cost preserving orbits of size 8. Exactly 170,880 normalized assignments attain 16, giving 1,367,040 labelled optimal completions for each fixed partial. The enumeration is not required for the minimax proof.

## Two reusable translations and their limits

- **Fourier, as suggested by the [Big O Speedrun Fourier lane](https://bigospeedrun.com/exact-dft):** Over the marked group, C_e=f_e⋆f_e is autocorrelation, so its Fourier values are |f̂_e|² with the usual transform convention. Once a completion is supplied, one can recover its entire shift-discrepancy profile by summing these spectra and taking one inverse transform. The formula above is stronger for this explicit construction: it computes the profile in factored form without any Fourier transform. This does not improve the general discrete Fourier transform bounds.
- **Integer programming, suggested by [Aggarwal–Morolia](https://hexagonmath.org/pdf/2612.01866v1):** To add arbitrary completion restrictions, use one decision bit per missing unordered edge. For each shifted comparison, the second bit is either a permuted bit or its complement according to the marked representative; encode disagreement as an XOR with four linear inequalities, and bound each shift's sum by a common integer. The cited manuscript tests a covering certificate using a matrix inequality or splits along independent integer forms, grouping directions using Gaussian estimates. Here the explicit involution average is instead an exact lower certificate, and the matched product is the primal witness; no lattice algorithm or unverified speedup is needed.

The [degree-seven Fano omission census](https://github.com/eliottcassidy2000/math/blob/6e71d89f694fe2920fe5c4d7d48236d21f09b368/research/project11_degree7_three_omissions_partial_descent_exact_census.md) uses incidence and trace-dual ratios to select actual survivor directions. In this theorem the rank-three nonincidence graph instead supplies a Hall matching between involutions and masks. It is a precise difference in what the same geometry reads, not a transfer of the census or an absolute-shtuka construction.
