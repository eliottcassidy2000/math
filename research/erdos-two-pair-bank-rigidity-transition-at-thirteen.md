# Hidden-pair optimal cut banks: first loss of labeled rigidity is at thirteen

**Proved.** The 11- and 12-site relative optima have unique normalized labeled banks; their smallest attaining integer banks have 5,159 and 17,215 tests. At 13 and at 24 sites the normalized labeled bank is not unique. At 24 there is an explicit signed trade on 128 size-eight cuts. This answers the labeled rigidity question left open by the [11–40 saddle certificates](https://github.com/eliottcassidy2000/math/blob/1c2c8c6d1c883481555b66c1c14cd6145368a95e/research/erdos-two-hidden-pair-banks-size-11-through-40.md).

Use the same OR query (does the cut cross at least one of the hidden matching's two disjoint edges?), with complements identified. Let u be the difference between an exact attainer and its symmetric normalized counterpart.

## Small sizes: the pinned Fourier coordinates and the omitted polynomial

At 11 and 12 the three dual types (4), (3,2), (2,2,2) all have strictly positive mass, and every labeled comparison of each type must bind. The three tests in the [ten-site pinning proof](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md) use only disjointness on at most six sites: the shared-edge touching family equates all edge coefficients and pins every four-set to the trivial coefficient; the partner swap in a four-set then pins edges; the shared-edge disjoint family pins six-sets. These identities are unchanged at 11 and 12. Subtracting the common Fourier constant changes only the trivial cut in the inverse transform. Off that cut the remaining inverse is full parity times an omitted-site polynomial of degree ≤ n−8. This is the setup in [Riemann's slice lemma](https://github.com/eliottcassidy2000/math/blob/66c928fd193a76ee4f0d38600f4503ab32117e05/research/riemann-hidden-pairs-forbidden-slice-polynomial-criterion.md).

At 11 the upper certificate allows sizes 2,3,5 only. Excluding singleton and size-four cuts gives exactly the 11-site hypothesis in Riemann's lemma. Therefore u vanishes. The 11-site saddle and strict exclusion also appear in [Hardy's certificate](https://github.com/eliottcassidy2000/math/blob/89b30a81e2351f9f02a585acd0776d1b57b2e411/research/hardy-two-hidden-pairs-dual-drops-third-type-at-26.md).

At 12 allowed sizes are 3,4,6 only. The degree-four omitted polynomial q vanishes at levels 1,2,5,7,10,11. Fix two coordinates and form the swap difference by setting them to 10 and 01 and subtracting. In ten variables it has degree at most three and vanishes at levels 0,1,4,6,9,10. Take a second swap on any two remaining sites. This polynomial of degree at most two in eight variables vanishes at levels 0,3,5,8. The two central zeros imply symmetry by the degree-two slice lemma, and the extra endpoint forces zero. Thus the first swap difference was symmetric, hence zero by its six layers. As this works for every first pair, q is symmetric and its six layers kill it. The Fourier constant can only leave a contribution at the trivial cut, where u is zero. This proves uniqueness. Taking the least common multiple of the normalized per-cut denominators gives the stated exact attaining sizes, not just symmetric minima.

## Thirteen sites: too many allowed cuts for the binding comparisons

Every binding row has Fourier character size ≤6. Indeed one matching's response is 1−(1+χ_a)(1+χ_b)/4, which uses only names in its support. For binding comparisons the union of the two supports has at most six names; complement invariance gives even weights. In general subtracting two Boolean responses in Hamming distance amounts to their XOR, still depending only on the same union.

At 13 all 2,717 cuts of sizes 3,4,6 have positive weight in the symmetric bank. But the entire Fourier space through weight six has dimension at most 1+78+715+1716=2,510. Thus some nonzero rational vector supported on the allowed sizes is orthogonal to this space, including the constant (it preserves total mass). Adding a sufficiently small rational multiple preserves nonnegativity, retains all binding values, and preserves strict slack for every other comparison, since there are finitely many. This gives nonsymmetric optimal weights, whose denominators can be cleared. At 8–10 the earlier rigidity results are in the [nine-site proof and its eight-site note](https://github.com/eliottcassidy2000/math/blob/a6fba45c232dd8520f643c4c43e0fa33ce7f658d/research/two-hidden-pairs-nine-sites-fourier-rigidity-and-puncturing.md) and the ten-site reference above. The transition here is for that line of site counts starting at eight.

## A named trade at 24 sites

Choose seven disjoint labeled pairs and one fixed site outside them. For each of the 2^7 selections of one site per pair, add the fixed site to make a size-eight cut. Give it sign (−1)^j where j is the number of second choices. Every function involving at most six named sites pairs to zero with this signed bank: one of the seven pairs is untouched, and reversing that selection cancels. In particular it preserves all binding comparisons on at most six names, as well as total mass. The symmetric bank has strictly positive weight on the whole size-eight layer, and only the three types on at most six names bind. The same small-perturbation argument therefore gives labeled nonuniqueness, despite exact total masses on sizes eight and twelve. More generally this seven-pair trade applies on any positive size-k layer with 7 ≤ k ≤ n−7 and binding comparisons involving at most six names.

The trade is on a cube of labeled cut choices, not a Golay decoding correspondence and not a Gilbreath proof. Nonuniqueness does not imply the smallest attaining integer bank is reduced.

## Exact dimension at 13: 208, not merely a lower bound

The kernel through weight six is the whole direction space of the optimal face: the three positive dual types pin all low coefficients to the trivial coefficient, which is zero after normalization. Conversely all sufficiently small perturbations in the kernel are feasible, by strict slack elsewhere. Here is a block rank calculation giving **exactly 208** dimensions, and showing they are all harmonic cubics, as in the degree-three perturbation.

For an array a on j-subsets with zero contraction on all (j−1)-subsets, put f_a(S)=Σ_{I⊂S, |I|=j} a_I. Such arrays have dimension C(13,j)−C(13,j−1). For each k≤6, these lifts for j≤k are a direct sum giving all functions on the size-k slice. Indeed the subset-raising map U (sum over codimension-one subsets) and its adjoint downward map D satisfy DU−UD=(13−2j)I on j-subsets. Taking norms shows U is injective for j<13/2. Orthogonally split each j-space as the image of U from j−1 plus ker D and iterate, noting repeated U is the lift times a factorial.

Now choose a Fourier row combination on the layer r of character labels using the same lifted array b_R=Σ_{I⊂R, |I|=j} a_I. On cuts of size k it is
`Σ_{|R|=r} b_R χ_R(S) = (-2)^j f_a(S) K_{r-j}(k-j;13-2j)`,
where K_l(x;m)=[t^l](1−t)^x(1+t)^(m−x). To see it, set A_l=Σ_{|I∩S|=l} a_I. The lower binomial moments of A_l vanish by the contraction hypothesis, while A_j=f_a(S). Hence A_l=(-1)^(j−l)C(j,l)f_a(S). Expand by I first in the Fourier sum and use the binomial theorem; the factor 2^j comes from ((1+t)+(1−t))^j. For k<j the same contraction argument gives zero directly.

Rows use even r up to six and columns use allowed cut sizes k≥j in {3,4,6}. The ranks of these small integer evaluation matrices for j=0,…,6 are 3,3,3,2,2,1,1. For direct checking the matrices are:
- j=0, multiplicity 1: (1,1,1), (18,6,-6), (-25,-29,15), (-36,36,-20)
- j=1, multiplicity 12: (7,5,1), (21,-5,-5), (-42,-14,10)
- j=2, multiplicity 65: (1,1,1), (20,8,-4), (14,-14,6)
- j=3, multiplicity 208: (7,5,1), (35,5,-3)
- j=4, multiplicity 429: (1,1), (10,-2)
- j=5, multiplicity 572: (1)
- j=6, multiplicity 429: (1)

Only j=3 loses a dimension of its layer coordinate, so the kernel is exactly C(13,3)−C(13,2)=208 dimensional. In particular adding the harmonic cubics exhausts the face, not just a family of sample trades. This separates real nonuniqueness from the still-open smallest integer bank at 13.
