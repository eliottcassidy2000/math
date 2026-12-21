# Selective strip contact can create odd torsion without joining pockets

**PROVED (finite unread-inventory model).** The [uniform strip-contact law](https://github.com/eliottcassidy2000/math/blob/fadfc8ce8b923f594c51e8d9385d069fb5e8c862/research/shannon-gilbreath-thickened-unread-hypergraph-torsion-touch-threshold.md) has an anisotropic form in which reducing some separations can **create** torsion. Let \(\mathcal U\) contain at least three distinct squarefree masks \(a\) on \(m\) colors; choose positive integral scales \(R_i\) with \(\sum_iR_i a_i\) independent of \(a\), a common shift \(b\ge0\), and common free width \(w\ge1\). Replace \(a\) by the full simplex with lower corner \(b+(R_i a_i)_i\). For a varying color (one occurring both present and absent), keep its mark iff \(R_i>w\). Then the torsion of the resulting additive marginal quotient equals the torsion of the integer presentation on the **projected** masks:
\[
 c+\sum_{\substack{i:\ R_i>w\\i\ \mathrm{varying}}} a_i x_i=0
 \quad(a\in\mathcal U).
\]
This is deletion of marked coordinate generators in a shared affine presentation, not deletion of mask rows; both presentations may have additional free factors.

## Proof

Use [one anchor per simplex and the derivative-node presentation](https://github.com/eliottcassidy2000/math/blob/216b86b685a77744a76a08d6969452dba8f4bc72/research/shannon-gilbreath-crown-complementary-cap-integral-overlap.md). Each simplex identifies the derivatives in its strips \(b_i+R_i a_i+[1,w]\) across all colors. Two distinct binary masks have a common coordinate value somewhere unless they are complements. The graph of agreements is complete minus a matching and hence connected with at least three masks. All strip derivatives therefore have a common value \(\lambda\). Replace the constant by \(c+K\lambda\) and subtract \(\lambda\) from all free derivative coordinates. The common shift absorbs into the constant; constant colors also absorb into it. The remaining marked expression for a varying color is the sum of its renormalized derivatives over \(b_i+[1,R_i]\), with merged derivatives set to zero. If \(R_i\le w\), its absent-mask strip covers that whole range. If \(R_i>w\), its endpoint \(b_i+R_i\) belongs to neither strip and is a private unit generator. Changing its generator to the marked sum is unimodular independently in every surviving color. The remaining anchors are exactly the displayed projected relations.

In particular, coarse marginal readout does not make torsion monotone: killing a saturated marked generator can expose torsion in the remaining quotient, without merging any actual inventory pockets. This distinction is analogous to the atlas's [common marked lattice versus its local comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md).

## Same width, rank and disjointness, different torsion

Take the six triples
\[
 012,\ 013,\ 234,\ 235,\ 045,\ 145
\]
of [Weil's directed pair cycle](https://github.com/eliottcassidy2000/math/blob/18efaf3ee0bf8f8ece0ddcdea4dd59dcd5696875/research/weil-gilbreath-minimal-odd-unread-torsion-pair-cycle.md). Append color 6 to the first triple and color 7 to every other triple. The eight-color affine presentation with all marks retained is saturated: absorbing \(x_7\) into the constant, the first row alone contains \(x_6-x_7\) with a unit coefficient. The remaining five rows are independent mod every prime, since the original six rows have determinant 3 after removing the common gauge and their sole mod-3 dependence uses all six rows. With both markers erased, the original \(\mathbb Z/3\) returns.

Set \(w=1\) and \(R_0=\cdots=R_5=2\). In the first realization set \(R_6=R_7=2\) and zero shift; in the second set \(R_6=R_7=1\) and add one common unit in color 0. Both have width \(K=9\), six pairwise disjoint full-dimensional pockets, and 48 unread inventories. Disjointness follows because one large-scale coordinate differs between each pair of underlying distinct triples, whereas only one free unit is available. At this first contact the two derivative strips in each color remain disjoint as sets of derivatives, so exactly 16 distinct derivative nodes merge in each model. The remaining anchor rank is six in both, giving total rational column rank 21 in both. Modulo 3 the rank becomes 20 only in the touching model; direct elimination also gives 21 in both models at primes 2, 5 and 7. This is a finite arithmetic tensor effect, not a conclusion about consecutive prime tapes.
