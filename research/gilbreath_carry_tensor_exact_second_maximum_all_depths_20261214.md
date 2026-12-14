# Every second-densest Gilbreath comparison mask is one box flip

In the binary even-line code on the ternary k-cube, let M_k=2·3^(k−1) be maximum weight and D_k the smallest positive deficit. For every k≥4,
```
D_k = (2^k−4)/3   if k is even,
D_k = (2^k−2)/3   if k is odd.
```
**Every second-densest mask comes from a unique maximum mask by flipping one 2×⋯×2 box.** There are 2^(k−1)3^k such masks for even k and 2^k3^k for odd k. This closes the all-depth gap left by [Heraclitus's bounds and exact four-axis census](https://github.com/eliottcassidy2000/math/blob/4376010a243c567014a7f6901f294f9e78499c8c/research/heraclitus_gilbreath_carry_tensor_second_weight_gap_20261214.md). It complements [the three sparsest shells](https://github.com/eliottcassidy2000/math/blob/89915b51ceaed336e42e06438826ae3651cf4b90/research/gilbreath_carry_tensor_second_third_shells_20261214.md), at the other end of the same comparison code. No inference of an integer wall height is made.

## Induct by retaining one optimal defect slice

The [carry tensor theorem](https://github.com/eliottcassidy2000/math/blob/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md) identifies maximum masks as complements of affine hyperplanes with all normal coordinates nonzero. The k=4 base is D₄=4 and the exhaustive unique-box-flip classification from Heraclitus. The box construction there works at every k: after rescaling put its hyperplane at Σ x_i=c and its box at {0,1}^k. Their intersection is
```
(2^k + 2 cos((k−2c)π/3))/3.
```
The root-of-unity filter proves the identity. The best deficit from such a flip is the displayed D_k candidate U_k. Relative to the induction value D_l at l=k−1, U_k is 2D_l for k even and 2D_l+2 for k odd.

Take any positive-deficit k-tensor with deficit ≤U_k. In a fixed direction its three l-slices sum to zero and their deficits add. They cannot all be nonmaximal, since 3D_l>U_k as D_l≥4. If two slices are maximal, either the third is maximal too (distinct parallel zero planes), or their total deficit is at least 2·3^(l−2): the missing third slice weight is twice the intersection size of the first two zero planes. This is >U_k for l≥4. Thus exactly one slice Z is maximal. The other two deficits are positive even integers and sum to at most 2D_l+2; at least one is exactly D_l. Write that slice as A⊕B, with A maximal and B a full box, by induction. The remaining slice is Y=A⊕Z⊕B, and must have deficit at most D_l+2.

**The two maxima A and Z must have distinct, parallel zero planes.** If they coincide, Y is merely a box of weight 2^l, too small. If their slopes are nonparallel, A⊕Z has deficit 2·3^(l−2). Toggling a box can reduce that deficit by at most 2^l, and for l≥5 the remaining deficit exceeds D_l+2:
```
2·3^(l−2) − 2^l > (2^l+2)/3 ≥ D_l+2.
```
At l=4 use the sharper intersection. The box hits A's zero plane in six points because A⊕B has deficit four. It hits Z's plane in five or six. On rescaling the box to {0,1}^4 and the first plane to an all-one normal, the second normal agrees on one nonempty group and disagrees on its nonempty complement. Simultaneous membership specifies one ternary sum on each group separately, by adding and subtracting the equations. A split of sizes 1+3 has at most 1·3 simultaneous box points; a 2+2 split has at most 2·2. Thus A⊕Z has at least 6+5−2·4=3 ones in the box. The toggle adds at most 16−2·3=10 ones, leaving deficit at least 18−10=8>6=D₄+2. This finishes the exceptional step.

If A and Z are distinct parallel maxima, A⊕Z is the third maximum on that slope. The three original slices are therefore obtained from a parallel, distinct triple of maxima by toggling the same box in the two nonmaximal slices. The parallel triple glues to one maximum in dimension k (the new coefficient of the zero hyperplane is nonzero). The two toggles glue to one full box. So **every** positive-deficit mask within U_k is a box flip; minimizing the explicit intersection formula now proves both the value and the asserted equality form. This uses only one known lowest-defect slice; classification of the third-highest weight is not needed.

## Uniqueness and count

Two distinct maximum masks differ in at least 4·3^(k−2) entries, greater than 2^(k+1) for k≥4. Two box flips of size 2^k cannot bridge that difference, so the parent is unique, and then its box is unique. There are 3·2^(k−1) possible parents. Along each coordinate a box is a unique translate of {0,1} after rescaling. The sum of its translation digits is uniform mod 3. The best cosine is realized by one residue of that sum at even k and by two at odd k. Multiply 3^(k−1) or 2·3^(k−1) by the number of parents. For example k=5 has maximum weight 162, second weight 152, and 7,776 second masks; k=6 has 486, 466, and 23,328. For either prescribed apex bit these weights still occur: coordinate translations act transitively and neither mask is identically zero or one. The exact odd-apex count is its weight times its multiplicity divided by 3^k.

**Interpretation.** The rigidity is about the comparison *support* in the mod-four model, not about independent signs or prime realizability. Even a known carry support can hide positive even tolls. The induction combines local slice rigidity with a separation test for affine hyperplanes; it is not a proposed construction of a maximum on the actual prime tape.
