# One isothermal stress field: five sites with 11 paths, four 5-path cards

This develops the [fixed-net stress normal form](../five_stress_connection_atlas_20261112/STRESS.md), the [five-row pressure probe](https://github.com/eliottcassidy2000/math/commit/33e3c2a627824d6ae16ee4a73aebe3163092cef0), the [marked golden-quintic stress circuit](https://github.com/eliottcassidy2000/math/commit/f6e700e55f22661442004aeaceeeaa2f9e3dbacb), and the [parallel four-card responses](../four_card_fractal_seam_20261208/README.md). The five constants are those of the local body-force-free homogeneous isotropic model with a fixed regular isothermal net and no prescribed tractions; this is not a statement that arbitrary nets or prescribed boundary conditions always leave five free constants. See [Neményi's original paper](https://doi.org/10.1002/zamm.19330130506) and [Sáenz's inverse problem](https://link.springer.com/article/10.1007/s00707-008-0118-3).

## One fixed net and one fixed field

On the upper half-plane use Z(z)=(2/3) z^(3/2), a fixed analytic branch, so h=(Z')²=z. Use the real amplitude λ=2|z|²−3. The deviator q=zλ and pressure p=p₀−(4/3)Re(z³) satisfy the normal form and q_(bar z)=−p_z. The five-dimensional solution family allows four real amplitude coefficients and one independent additive pressure; we take just this one field (with arbitrary p₀).

Take samples z=x+i with x=(2,1,0,−1,−2) in that order. Their amplitudes are (7,1,−1,1,7), and Im(conj(z_i) z_j)=x_i−x_j is positive for i<j. Hence the determinant comparator Im(conj(q_i)q_j)>0 starts from the total order and reverses the cut at the middle sample. All sampled deviators are nonzero and all pair comparisons nondegenerate. The amplitude does vanish between samples; there the principal directions are undefined, but the prescribed isothermal net remains regular. A connected fixed-net region with amplitude nowhere zero could not realize this sign change.

The first two sites L, last two sites R, and marked middle s satisfy L→R→s→L. Thus the five-site tournament is C₃[TT₂,TT₂,1]. There are four directed triangles (one choice from each of L,R), and one directed pentagon (both blocks used in their internal order). All odd directed cycles contain s, so the odd-cycle packing identity gives H=1+2(4+1)=11. Deleting any exterior site gives C₃[TT₁,TT₂,1] up to converse or cyclic rotation of the block names, the strong four-card with H=5. Deleting s gives TT₄ with H=1. In particular,

    the marked deletion counts are (5,5,1,5,5); their sum is 21.

Here 21 is a real invariant of the 11-path specimen, but it is the sum over different deletion fibres, **not** a forbidden Hamiltonian count made physical.

This is the actual outer-port 11 from the four-card TT₂ experiment. It realizes the 5 in its deletion cards on the same net and stress, rather than trying to change a five-site response from 5 to 11 by altering a single arc. The earlier five-row moment trade gave 9→11 using two sets of sites with equal amplitude sums; this one changes only the sample set by deleting a site. The golden-quintic stress circuit's fixed-site cut restriction remains intact.

## Which counts can a line of samples see?

For this net on y=1, any permitted λ restricts to a real quadratic in x, so the sampled sign word has at most two sign changes. The global sign has no effect on the comparator. With zero or one change the tournament is transitive: for a two-block word the cut simply swaps the order of the two transitive blocks. With two changes all three nonempty runs are transitive, and their quotient is C₃. Conversely any sign word with at most two changes on the line is obtained by placing real roots in the relevant gaps, with an appropriate leading sign. This completely classifies the line-sampling image, independent of the actual sample gaps. Collinearity reduces the amplitude evaluation space to dimension at most three, not five; the other coefficients are invisible to these samples.

At four sites the possible counts are exactly {1,5}. At five sites the positive three-run length multisets are {3,1,1} and {2,2,1}, so the possible counts are exactly {1,9,11}. In particular five paths on this line is not a hidden five-site stress state. The right way to keep the same field is to keep a marked deletion card.

More generally one negative site with a positive sites before it and b after it, a,b≥1, yields

    H=2+(2^a−1)(2^b−1).

Every odd circuit uses the negative site, and chooses a nonempty subset of each wing whose combined cardinality is even. The even-minus-odd number of nonempty subsets in either wing is −1, so twice the number of permitted pairs is (2^a−1)(2^b−1)+1. The odd-cycle identity completes the formula. This excludes 7 and 21 in this branch because 5 and 19 are prime but are not Mersenne numbers. It also excludes 63, since 61 is prime and not Mersenne. So the sign-line branch does not explain why the full tournament spectrum reopens at 63; additional marked interiors or sampling geometry are necessary.

## Inverse-design payoff

The literal stress construction fixes the net, then sets a finite sign word, then varies the marked design (which samples stay). Four of the five deletions return the same small template and one deletes the switch entirely. This is a small example of an inverse selector with a distinguished port and a proof that all nominally similar deletions are not interchangeable. It ties the five- and eleven-path values to the four-card seam without treating Neményi's parameter count as a Hamiltonian-path theorem or a proof of Chan–Pak.

Run replay.js for the signed determinant counts and a check of the one-negative formula on small wings.
