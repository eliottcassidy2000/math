# The first two surplus slots localize rational cubic cancellation

**PROVED** as a structural classification up to the small packets stated below. The [odd-arity maximal-plane result](odd_fermat_maximal_planes_defect_one_classification_20261210.md) forces pairing at \(2d+1\) rational slots. At \(2d+2\), the first nonsplit cubic identities are known by [rotation packets](pollock_first_unpaired_rational_cubic_rotation_packets_20261210.md). Here all genuine cross-direction cancellation at this budget is localized to **one** rank-two six-slot block or **one** rank-three eight-slot block. In particular two independently live rank-two blocks cannot occur with only two surplus slots over \(\mathbb Q\).

Let \(2d+2\) rational linear forms span dimension \(d\) and have identically zero sum of cubes. Group proportional nonzero forms. Call a group live if its scalar cube coefficient, after choosing any common representative of its direction, is nonzero.

- If there are no live groups, every group cancels on its own. With all slots active, this means either \(d+1\) opposite pairs (their directions need not be independent), or \(d-1\) opposite pairs and one internally cancelling four-slot line, with these \(d\) directions independent. Three-slot internal groups are impossible over \(\mathbb Q\) by the cubic case of Fermat.
- If any group is live, all slots are active. Every nonlive group is an opposite pair. Their directions, and the live span, are independent of one another. The live part is either rank two on six slots, with five or six distinct projective directions, or rank three on eight slots, all distinct.
- In the rank-three case the eight directions lie on a smooth conic or on two lines with four per line and their intersection unselected, by the [sharp rank-three weighted classification](odd_power_cancellation_rank_three_conic_classification_20261210.md). The actual weights must still be realizable as cubes of the rational form scales; the geometric condition is necessary, not sufficient by itself. Both geometric types have realizations, by the [rotation packet on a smooth conic](pollock_first_unpaired_rational_cubic_rotation_packets_20261210.md) and the [two-line counterpart](https://github.com/eliottcassidy2000/math/commit/2ab41871f6019ddd5dae7cb37fdd5307c2f03d2a) (see also the exhibit below).

For any odd degree \(m\ge5\), the same \(2d+2\)-slot budget admits **no** live groups, by the [weighted directional redundancy bound](odd_power_directional_redundancy_threshold_20261210.md): a live relation of rank \(r\ge2\) needs at least \(2r+m-2\) distinct directions, while the internally cancelling part costs twice its rank. This does not exclude unpaired higher powers within a single proportional group.

## Count live directions separately from repeated scales

The inactive-coordinate case of the cubic claim follows from the \(2d+1\)-slot theorem, appending zeros as necessary. Assume all forms active, let \(r\) be the live rank, and \(g\) the number of internally cancelling direction groups; then \(r+g\ge d\) and the live **slot** count is at most \(2d+2-2g\le2r+2\). After merging live proportional groups, keep the nonzero weights and let \(V\) be the evaluation code of the live directions, normalized at a common generic input so that \(1\in V\). The weight vector annihilates its third coordinatewise power \(V^{\langle3\rangle}\).

For completeness the active-block dimension bound follows as in the weighted decomposition from [Schur-product Kneser, Mirandola–Zémor Theorem 3.3](https://arxiv.org/abs/1501.06419). The coordinatewise stabilizer algebra of \(V^{\langle3\rangle}\) is a partition algebra. Restrict to one of its coordinate blocks, with evaluation code \(V_i\) of rank \(r_i\). Its cubic-power stabilizer is scalar (a finer stable projection would split the partition), and the quadratic-power stabilizer embeds in the cubic one, since multiplication by \(V_i\) sends the former preservation relation to the latter. Kneser twice gives
\[
 \dim V_i^{\langle3\rangle}\ge 3r_i-2.
\]
The full-support weight vector restricted to that block annihilates the power code, hence there are at least \(3r_i-1\) distinct directions there; in particular \(r_i\ge2\), since distinct direction rows cannot form a larger rank-one block. Also \(\sum_i r_i\ge r\). Thus the total live direction count is at least \(3r-\lfloor r/2\rfloor\).

The count \(2r+2\) now forces \(2\le r\le4\). At \(r=4\) it forces ten singleton live slots, split into two rank-two blocks of five. The original unweighted sum cancels separately on each block (the stabilizer idempotents preserve the power code), impossible for rational five-slot rank-two forms by the [five-slot rigidity theorem](cauchy_pollock_affine_cubic_cancellation_two_pairs_20261210.md). At \(r=3\) exactly eight distinct live directions fit. At \(r=2\) five distinct directions are the only possibility below six slots, but five slots would again be the excluded rational identity. So there are six slots, with either all six distinct or one repeated direction. In every live case the inequality on the number of slots is tight: \(g=d-r\) and each internally cancelling group has two slots. This gives independence of the live and paired parameter spans. Conversely any one such live block together with independent opposite pairs extends to the stated rank and length.

The five-direction binary case with one repeated scale has a finite coefficient test for any prescribed directions: after a projective chart, use the unique inverse-Vandermonde weight on five points. At four singleton directions the scaled weights must be rational cubes; at the repeated direction the weight must be the sum of two nonzero rational cubes. This description does not assume such a packet exists for arbitrary choices of the five directions.

## An elementary reducible-conic exhibit

A two-line live rank-three example can be written just by matching two cubic sums, without a finite rotation group. Take any rational \(v>1\), put \(u=v^{-2}\), and define
\[
 F_X=(Z+X)^3+(Z-X)^3-(uZ+vX)^3-(uZ-vX)^3 .
\]
Its mixed \(ZX^2\) coefficient vanishes by \(uv^2=1\), so \(F_X=2(1-u^3)Z^3\). Use \(F_X-F_Y=0\) on independent \(X,Y,Z\), making each negative term a cube by negating its linear form. The four \(X,Z\) directions and four \(Y,Z\) directions are all distinct: in either line the two slope magnitudes differ because \(v/u=v^3>1\), and none is the intersection direction \(Z\). The total rank is three. This is a one-parameter family of rational unweighted two-line examples, compatible with the separate [symmetric split-cubic study](https://github.com/eliottcassidy2000/math/commit/2ab41871f6019ddd5dae7cb37fdd5307c2f03d2a).

This is a slot-budget result. It leaves arbitrary higher-defect unweighted packets (in particular the eleven-direction rank-four question), positivity and congruences of tetrahedral indices, and Pollock coverage open.
