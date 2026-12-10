# The first cap-five Walsh shapes: circuits and inseparable tetrahedra

The [cap-three dictionary](slack_seminar_walsh_cap_three_exact_dimension_free_margin_20261210.md), obtained independently in [Gauss's note](slack_seminar_walsh_cap_three_all_dimension_exact_normal_forms_20261210.md), stabilizes by affine dimension three. At cap five, degree-five-dimensional patterns already occur. The following describes **all** the first four energy levels of the centered correction without a case search.

Let \(\delta:\mathbb F_2^d\to\mathbb Z\) have total \(-1\) and Walsh cap five. Center using the XOR of its odd coefficients, and put \(\alpha=\delta+\mathbf1_0\). Then
\[
\sum_x\alpha(x)=0,\qquad \widehat\alpha(f)\in\{-4,0,4\}.
\]
Conversely these conditions on an integer \(\alpha\) yield a centered cap-five deviation. Parseval gives an even energy \(E=\sum_x\alpha(x)^2\le14\). The description below is exact for \(E\le8\); no classification is claimed at energies \(10,12,14\). The location of the correction support is arbitrary relative to the marked origin.

| \(E\) | Exact shape of the nonzero correction |
|---:|---|
| 0 | Empty |
| 2 | Impossible |
| 4 | A balanced sign pattern on an affine 2-plane |
| 6 | Six distinct sites with XOR zero, signed three plus and three minus; an affine circuit of dimension four |
| 8 | A \(+2,-2\) pair |
| 8 | One double site outside an affine 2-plane, with one entry on that plane of the double site's sign and three of the opposite sign |
| 8 | Two disjoint affine tetrahedra signed oppositely, with the same vertex XOR and with intersecting affine hulls |

## The parity and separation tests

For any normal \(f\), regard \(f(x)\) as the number 0 or 1. Since \(\alpha\) sums to zero,
\[
\widehat\alpha(f)=-2\sum_x\alpha(x)f(x).
\]
Thus the test is precisely that the signed half-count is always \(-2,0,2\). Its parity is always even if and only if the XOR of the sites carrying odd coefficients is zero. If the total positive mass is at most three, that parity test already suffices.

Enumerating integer squares with zero signed sum up through energy eight is elementary. At energy two the two odd sites cannot XOR to zero. At energy four the only possible weights are two plus and two minus, and the XOR test means an affine plane. At energy six, a double site would leave two distinct odd sites and is impossible. The alternative is six unit sites with the asserted signs. Six distinct sites with XOR zero cannot lie in an affine 3-flat: its complementary pair would have to XOR to zero. They also cannot have affine rank five, because the six points have a nontrivial affine dependence. They are therefore an affine circuit of dimension four.

At energy eight, two doubles of opposite sign work. A single double leaves four odd sites, so those four form an affine plane and zero signed sum forces the \(1\)-against-\(3\) signs. The double lies outside that plane because the four odd entries occupy it. Both have total positive mass at most three. The remaining case has four positive and four negative unit sites. Parity now means the two groups have the same XOR. The only even signed half-counts that could still fail are \(\pm4\), and these occur exactly when a hyperplane separates the two whole groups. Two affine hulls are separable by a binary hyperplane exactly when disjoint: if disjoint, choose a character annihilating their two direction spaces but not their offset difference. If either group had XOR zero, both groups would themselves be planes, hence their disjoint point sets would be separated. Therefore both are genuine tetrahedra. Their common nonzero XOR lies in both direction spaces, so the total affine rank of an allowed pair is at most five.

## The dimension-five case is real

In \(\mathbb F_2^5\), set
\[
P=\{0,e_1,e_2,e_3\},\qquad
Q=\{e_4,e_5,e_4+e_5,e_1+e_2+e_3\}.
\]
They are disjoint tetrahedra. Their equal XOR is \(e_1+e_2+e_3\); their hulls share the line through 0 with this direction. They span all five dimensions. Then \(\alpha=\mathbf1_P-\mathbf1_Q\) is admissible and no affine relabeling compresses its corrected support below dimension five. This is the first energy at which the parity test alone fails; the additional test asks whether two separate views can actually be put on opposite sides of one cut.
