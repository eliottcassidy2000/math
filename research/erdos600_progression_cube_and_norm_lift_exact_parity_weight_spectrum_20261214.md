# Exact parity-cut codes of the progression cube and quadratic norm lift

Two actual cap-one test families for [Erdős #600](https://www.erdosproblems.com/600) have opposite behavior under the [even-triangle parity repair](https://github.com/eliottcassidy2000/math/blob/12b2cc3a3382c18ffa9f16a59c7a36c24e12c9ca/research/erdos600_same_order_gain_triangle_parity_cut_20261214.md):

- The ternary progression cube on n=3^(k+1) vertices has a binary triangle-kernel of dimension 2+2k, with minimum nonzero mark weight **4n/9**. Its whole weight distribution is explicit.
- The quadratic norm lift and every synchronized tensor power have kernel dimension **two**, consisting only of unions of two whole parts. No mark has weight below n/2, even though their joint insertion reservoirs are large. Adding internal triangles in two distinct parts kills that kernel entirely.

These are exact test-family statements, not a conclusion about parity kernels of actual extremizers. The proof extends the [cyclic two-tag parity-kernel calculation](https://github.com/eliottcassidy2000/each-problem/blob/11eb4397626728b9602df6e56afbc7bb342292e1/erdos-600/progression-parity-kernel-exact-rank-obstruction.md) to these two different shift sets.

## Character rule on an odd abelian group

Let the prescribed triangles be (A_x,B_(x+t),C_(x+2t)) for x in an odd-order finite abelian group V and t in a nonempty set S. Work over a characteristic-two extension containing the roots of unity of order dividing the exponent of V. Its characters diagonalize translations since |V| is odd. For a fixed character χ, the three mark coefficients satisfy one row (1,χ(t),χ(t)²) for each t∈S, up to replacing χ by its inverse. This is Vandermonde, with rank min(3,|χ(S)|). The binary kernel dimension is therefore
```
Σ_χ max(0, 3−|χ(S)|).
```
Extension of scalars does not change the rank of the binary incidence matrix. The calculation concerns the stated triangle set, which is the actual triangle set of the cap-one hosts used here.

## Ternary cube: ranks and weights

For the [ternary progression cube](https://github.com/eliottcassidy2000/math/blob/7ed0d77b59bef1f653d7727762ea86b551cfffee/research/erdos600_diameter_two_progression_cube_page_reservoir_20261214.md), take V=F₃^k and S={0,1}^k. A support-one frequency sees exactly two values on S; a frequency with at least two nonzero coordinates sees all three (choose shifts using either of two supported coordinates separately or both). Thus after the constant mode of dimension two, only the 2k support-one frequencies survive.

For each active coordinate, an F₄ generator of the frequency kernel is (ω,ω²,1), using χ(1)=ω. Pair the conjugate frequencies to make a binary mark: for any nonzero coefficient in F₄, each part receives a cyclic translate of the ternary trace word (0,1,1). The part constants are even as a triple (000 or one of the three vectors with two ones). Hence for m active coordinates, the expected sign within any part before the constant is (−1/3)^m, by the product over independent ternary labels. The two possible total weights are
```
w0(m) = (n/2) [1−(−1/3)^m]        multiplicity C(k,m) 3^m
w2(m) = (n/2) [1+(−1/3)^m/3]      multiplicity 3 C(k,m) 3^m .
```
Add multiplicities if the weights coincide. The minimum nonzero weight is 4n/9: m=1 with two part constants suffices, and m=2 with no constants ties if available. The exact regular parity-repair guarantee is largest among these weights at the smallest mark: the finite gain factor decreases throughout the relevant range 4/9≤marked fraction<1/2. For β in that range its logarithmic derivative is 1/β−2/(1−2β)+1/(1−β)+1/(1−β−1/n), which is negative for n≥9. In particular the guaranteed additional count is at least the ceiling of (2/25)e(n−3)/(n−9/5). This does not replace the [stronger special-purpose progression-cube batch](https://github.com/eliottcassidy2000/math/blob/098a5db06a0baa2e8a1808f33fbb0dfc9b918162/research/erdos600_progression_cube_constant_fraction_tripartite_lift_20261214.md).

## Norm lift: no nonconstant character survives

For the [quadratic norm lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md), V=F_(q²)×F_q, q a power of three, and S={(u,Q(u)): u∈F_(q²)} for the norm Q. If a nontrivial character has zero coefficient on the last coordinate, its horizontal exponent is a nonzero F₃-linear form and ranges over all of F₃. Otherwise write its exponent as Tr_(q²/3)(a u)+Tr_(q/3)(b Q(u)), with b≠0. Completion of the norm square absorbs the horizontal linear form: the polar term of Q is the relative trace of u times the conjugate of the shift, and b is invertible. The norm is onto F_q (including zero), and the absolute trace is onto F₃. Thus every nonconstant frequency sees all three values. A nonconstant product frequency does likewise on S^K by varying a single nonconstant coordinate. Only the constant mode therefore survives, with its three nonzero marks of weight 2n/3.

The [zero-codegree palette](https://github.com/eliottcassidy2000/math/blob/e9184efb96ea43e565808836ff804884c146c4be/research/erdos600_norm_repair_maximum_cliques_unique_sink_cubes_20261214.md) can have nonlinear maximum cliques and the whole test host can have many insertions, but neither implies a small even-triangle mark. Conversely an added triangle wholly inside a part forces that part's constant bit to zero. Adding one such triangle in each of any two parts, with old triangles retained, kills the code. This includes restoring vertical triangles in the [q=3 polar construction](https://github.com/eliottcassidy2000/math/blob/e70951dee7b11976763dab3077d51ead9d511875/research/ramanujan_erdos600_norm_lift_brouwer_haemers_polar_direction_switch_20261214.md).

## Exact small-cut criterion in exponent three

More generally suppose V is an F₃-vector space. A sub-half nonzero even mark exists **if and only if** S misses an affine hyperplane. If S meets all affine hyperplanes, every nontrivial character sees all three values and only the three two-part marks survive. Conversely let a nonzero linear functional have at most two values on S. Translate the shift set to make one value zero (shifting labels in B and C by the corresponding constant with factors one and two). If there is only one value, mark one fiber of the functional in A and the same fiber in B and mark nothing in C. That gives weight 2n/9. If there are two values, reverse the functional if needed to make them {0,1}; the one-coordinate construction above with two part constants gives weight 4n/9. Either mark is strictly below half. Thus the geometric blocking condition is the exact obstruction to this particular repair, not merely a sufficient code-dimension threshold. This statement concerns progression triangles over exponent three; it does not claim every cap-one graph has such a Fourier dictionary.

[Replay](./erdos600_progression_cube_and_norm_lift_exact_parity_replay_20261214.js): binary elimination and exact weight counts on ternary cubes through k=5; the q=3 norm lift independently has rank 79 on 81 columns.
