# Two different sharp trade sizes at the 24-site plateau

The [23–24 plateau bank](https://github.com/eliottcassidy2000/math/blob/058c228e68cccaa55574505b2438ba22b9e3dd1a/research/lagrange-hidden-two-pairs-23-24-puncturing-plateau.md) is not labeled-rigid. Distinguish two requirements on a nonzero signed trade of total mass zero:

* preserving every labeled comparison in the three families that are tight in the symmetric 24-site bank: exact minimum support **128 cuts**, attainable entirely in the size-eight layer and giving another optimal integer bank of the same length;
* preserving **every** labeled comparison: exact minimum support **512 cuts**, attained by the balanced-layer nine-pair construction in [Weil's note](https://github.com/eliottcassidy2000/math/blob/f65e00ea6a9b980e39a8041acbeef38e1e40d628/research/weil-two-hidden-pairs-eventual-two-layer-optimum.md).

Here the minimum is for each specified invariance test, not for every perturbation that remains optimal but can alter a tight comparison.

## From distances to Fourier degree

Use x_i∈{−1,+1} for the cut side and χ_U=∏_(i∈U)x_i. Cuts are identified with complements. [Euler's pinning argument](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md) uses just labeled versions of (4), (3,2), and (2,2,2); it applies unchanged at 24. As the trade has zero mass, all Fourier coefficients of even weight through six vanish. The converse holds since such comparisons depend on at most six names and are complement-invariant.

To pin weight eight as well, select a desired eight-set, split it into two pairs of disjoint edges a,b and c,d, and compare those two matchings. Their no-crossing indicators are A=(1+χ_a)(1+χ_b)/4 and B=(1+χ_c)(1+χ_d)/4. Their distance indicator is A+B−2AB. Its only degree-eight term is −χ_(a∪b∪c∪d)/8; all lower terms are already pinned. Thus preserving every comparison is *equivalent* to zero Fourier coefficients through weight eight (including mass). The converse follows because two candidate matchings together involve at most eight names.

Choose one named site as an orientation anchor, x_anchor=+1. Every monomial of degree at most d in the other 23 variables, for d even, is an even character of degree at most d after multiplying by x_anchor when needed. Therefore the two trade conditions become the usual vanishing of all moments through degrees six and eight, respectively, on the oriented cube.

## Sharp support by paired swaps

A nonzero signed measure on a cube annihilating all polynomials of degree ≤d has support at least 2^(d+1). For d=0 the zero total mass needs two points. Otherwise choose a coordinate taking both signs in the support. The two restrictions are each nonzero and annihilate degree ≤d−1: multiply each test by (1±x_i)/2 before restriction. Induction gives at least 2^d points in each half. This proves both lower bounds on cuts without a factor-of-two loss from complementing.

For the 128-cut upper bound choose seven disjoint pairs, include one extra fixed site, and vary which end of each pair is included. Give a cut signed multiplicity +1 or −1 by parity of the seven choices. One of the seven pairs is invisible to any test using at most six names, so its two contributions cancel. The original bank has 13 copies per cut in this layer; adding the trade keeps all multiplicities nonnegative, changes only 128 cuts, and preserves total length. The changes are not constant on the size-eight layer, so the resulting bank is not symmetric. The tight labeled distances are unchanged. For the other five comparison types, the exact original distances are 9,674,496 for types (5), (4,2), (3,3), (3,2,2), and 9,671,168 for type (2,2,2,2), versus the tight value 6,449,664. These follow by counting unions of components with the 13- and 12-copy layers; a change of at most 128 cannot exhaust this slack.

For 512, choose nine disjoint pairs and three extra fixed sites in the balanced layer. Distinct choices are never identified by complementation because all contain the fixed sites. The same pairing cancels every comparison, now including those using eight names. This matches the support floor and does not change the length or any labeled distance. On puncturing to 23 sites either trade is still injectively labeled in its support: no two choices differ only on the deleted site, and any retained fixed signed coordinate can orient the cuts. For these two constructions such a fixed site remains (for the seven-pair construction there are ten unpaired sites with fixed side, and for the nine-pair construction six). The all-comparison trade remains invisible under restriction because all the smaller game's comparisons were already available.

The exact distinction is 128 changes to preserve the binding family versus 512 to preserve the full distance record. This does not give the shortest integer realizing bank; it perturbs a known realizing one at the same length.
