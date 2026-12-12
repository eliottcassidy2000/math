# A fully overlapping clipped signed-sum tape still leaves the full ordinal

[Euler's stencil theorem](https://github.com/eliottcassidy2000/math/commit/6161ec530a827c422a208a0d81a51d00cf5238fd) uses local finiteness; the complete prefix-sum tape does not have it. Nevertheless a stronger **global** bank of clipped reads is harmless if the coefficients and clipping thresholds are uniformly bounded. In particular one may append all clipped prefix sums and all clipped signed subset sums, including infinitely overlapping and even infinitely supported reads, to the existing locally finite observation bank. The exact, ever-growing prefix-sum tape is not included.

## Precise observation model

Let I=ω³ (or any countable ordinal whose nonempty final intervals have type ω³). Vertices are finitely supported nonnegative coefficient words, ordered by the largest differing coordinate. Let a blue edge be certified by its comparison data: every pair with the same data under the specified exact probes of the certificate is blue. Suppose blue is triangle-free. The observations may be:

* Euler's locally finite bank of finite-support integer stencils on the difference word, clipped at their own finite thresholds, with its optional local modular data. A bounded number q of exact probes use this local bank or single coordinates; enlarge the bank by all singleton supports.
* In addition, any family of **global** signed linear reads on the difference word, with each coefficient in [−B,B] for one fixed integer B and each clipping threshold at most C for one fixed finite C. A read can be supported at every coordinate: evaluation is finite on every word. The full clipped tape is observed. Optional global modular observations of differences or both inputs are allowed if their moduli divide one fixed common integer M.

Then there is a blue-independent set of the full type ω^(ω³). Bounded exact reads of entire global stencils are not assumed; they could see the patch even when every named coordinate misses it.

## Plant isolation survives in the local bank

First restrict the coefficient at i to multiples of the lcm of M and the local moduli touching i. This is finite by local finiteness and makes all modular data zero. If some final interval has no blue pair on the restricted domain, we are done. Otherwise take (q+1)² blue witnesses as in [the coordinate replacement proof](https://github.com/eliottcassidy2000/math/commit/7c58027c3dd59c12820b975b4c804f7c13f1f0d6). Place each plant above all supports, local stencil incidences and exact probes of earlier plants. Thin to q+1 plants whose exact certificates miss all the other retained supports: when a later plant arrives, at most q earlier supports are hit by its exact reads, since no local stencil meets two plant supports. Color greedily with q+1 colors and take a largest class. Future upper words are placed above the supports of all local stencils incident to the retained regions and above every retained exact read.

Let H be the union of all retained plant supports, a finite ordered set. Choose a positive integer mark K_i for each i∈H, divisible by its imposed modulus and larger than either plant coefficient there. Make the marks superincreasing: K_i>4D times the sum of the previous marks, where D≥max(1,B) also bounds the absolute coefficients of each of the finitely many local stencils touching H. By scaling all marks afterwards, make K_min bigger than 2C and twice every local clip threshold incident to H. This leaves all divisibility, dominance, and upper-tail separation intact.

Enumerate the future upper words x_0,x_1,... in any enumeration, not necessarily ordinal order. Give them positive integer tags t_0,t_1,..., chosen recursively so that t_j≥2t_(j−1) and

    t_j−t_(j−1) > 1 + 4B(‖x_j‖_1 + ‖x_(j−1)‖_1) + 2C.

Then for any pair j>i the tag difference Δ=t_j−t_i is at least 1, exceeds 4B(‖x_j‖_1+‖x_i‖_1)+2C, and t_j≤2Δ. Encode upper word x_j by appending t_j K_i at every marked lower coordinate i. The ordinal order and its full type are unchanged.

## The global tape cannot see the replacement

If some encoded pair is blue, there is a whole plant missed by its q exact local probes. Replace the plant region in the **smaller-tag** endpoint by either of the two stored witness words. Compare the larger-tag endpoint minus the smaller-tag endpoint before and after any one of these replacements (reverse both signs if the ordinal comparison is opposite).

At each i∈H the unsigned lower difference is initially ΔK_i. Afterwards it is unchanged outside the selected region, and is t_j K_i−a_i or t_j K_i−b_i inside. Since 0≤a_i,b_i<K_i≤t_i K_i and t_j≤2Δ, every such lower difference lies in [ΔK_i,2ΔK_i]. For any global stencil meeting the changed region, take the *largest marked coordinate in its support*, whether it lies in the changed region or not. The contribution at that coordinate dominates twice the sum of all earlier marked contributions by the superincreasing choice. The contribution of the upper words in absolute value is at most B(‖x_j‖_1+‖x_i‖_1)<Δ/4, so it cannot change that sign or cause it to fall inside the clip threshold. Consequently every changed global read retains the same saturated sign. A global stencil missing the changed region retains its exact value. The local clipped reads follow the same argument, without any upper contribution for stencils touching the plant. The exact local probes and all modular data are unchanged.

Thus the two variants are both blue-adjacent to the unchanged larger-tag endpoint. Between the variants, their entire difference word is exactly that of the original plant. That preserves **every** signed linear stencil, including global ones, and the local exact probes of the plant miss all other retained regions and the common upper tail. The variants are joined by the original certified blue edge. This blue triangle is impossible; hence the full encoded domain is independent.

## Boundary of the result

Arbitrary overlap is not by itself enough to escape the clipped-stencil argument. In particular it deals simultaneously with all clipped signed reads having coefficients in {−1,0,1}, which is much more than the complete clipped prefix-sum tape. It does not handle unbounded exact prefix sums, thresholds tending to infinity *within the global bank*, or unbounded global modular precision: those can determine an exact global sum even of a finite patch. Nor does it decide [Erdős #592](https://www.erdosproblems.com/592).

Archive routes: [the Zeckendorf–Lucas signed seam](./kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md) tracks why an order must be preserved even when a sign changes under transport; [the 223/233 CRT join](./triplet_crt_223_233_20261004.md) separates local modulus enlargement from a true common lift; [the integral CRT height example](./kaczynski_integral_crt_height_gaps_unit_twists_225_20261212.md) distinguishes growing coordinate scale from unchanged projection. Here the superincreasing direction is chosen on finitely many planted coordinates, but it protects an infinite family of clipped reads at once.
