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

## A bounded cut dictionary at every energy, and rank still at most five at energy ten

There is an exact geometric test even for the higher energies. Write \(P,N\) for the positive and negative sites, and let \(M\) be the positive mass (also the magnitude of the negative mass). Replace positions by weighted marks, with their absolute coefficients as weights. In addition to zero XOR of odd sites, require the following:
> After deleting any collection of sites of total mass at most \(M-4\) from the two populations combined, their surviving affine hulls must intersect.

This condition is vacuous when \(M\le3\). It is exact: if the surviving hulls separate, an affine cut matching those surviving signs has signed half-count at least four. Conversely any cut with signed half-count at least four misclassifies at most \(M-4\) units of mass; deleting the misclassified sites leaves separate hulls. Parity restricts the non-failing half-count to \(-2,0,2\). The allowed energy is at most 14, so \(M\le7\) and the test only deletes up to three units of mass. This replaces the enumeration of all ambient hyperplanes by tests on the small signed support.

At \(E=10\), two doubles and two unit sites are excluded by the XOR test. With one double and six unit sites, the odd sites make a six-point circuit, as above. If the double sits outside its affine hull, a cut separating the two positive unit sites from the four negative unit sites extends to make the double positive (reverse all signs if needed). Such a cut exists: the affine hulls of the two complementary groups in that circuit cannot meet, because their meeting would express an affine dependence using an odd number from each group, while the only dependence uses all six. Thus in this weight profile the support has affine rank at most four, and it is classified exactly by the stated hull test with \(M=4\).

The ten-unit-site profile at energy ten has two groups of five, and the condition is that their affine hulls still meet after removing **any one** site from either group. Its affine rank is at most five, as follows. The XOR \(z\) of each five-point group is the same, and belongs to both hulls. If both groups have affine dimension three, \(z\) belongs to both actual sets: in a binary 3-flat, the XOR of any five sites is the fourth point of the plane spanned by their complementary triple. That contradicts disjointness. If one group is an affine 4-simplex, then \(z\) has all five binary barycentric coordinates equal to one in it. The common affine hull intersection \(K\) must meet each facet, since deleting the opposite vertex leaves that facet. It cannot be a point or line: in the line case, its second point would have all five barycentric coordinates zero, which is not an affine point.

If both groups are affine 4-simplices and \(K\) is an affine 2-plane, the two independent barycentric direction vectors in either chart have even weight and their supports together must cover all five entries. The three nonzero directions then have weights \(2,4,4\): any pair of directions spans the same support, and even weights 2 and 4 are the only options. Adding the two weight-four directions to \(z=(1,1,1,1,1)\) yields two simplex vertices contained in \(K\). This would happen for each simplex, but they are disjoint, and \(K\) has only three points other than \(z\). Thus \(K\) has dimension at least three in the two-simplex case. If only one group has dimension four, the other has dimension three and \(\dim K\ge2\). In both cases their total affine span has dimension at most five.

Therefore the dimension-five correction at energy eight already reaches the largest affine dimension available through energy ten. At energies twelve and fourteen, the same at-most-three-deletion test remains exact, without asserting a list of the resulting affine types.

## The energy-14 level is empty, not merely low-rank

Here is an integrality obstruction that eliminates the remaining energy-14 case **in every dimension**, including weighted profiles. Suppose \(\widehat\alpha\in\{0,\pm4\}\) and \(E=14\). Let \(Z\) be its zero-frequency set. Parseval gives \(|Z|=N/8\). For any nonzero translation \(x\), the integer autocorrelation
\[
R(x)=\sum_y\alpha(y)\alpha(y+x)
\]
is even: the terms pair under \(y\leftrightarrow y+x\). On the other hand Fourier inversion of \(\widehat R=16(1-\mathbf1_Z)\) gives
\[
R(x)=-\frac{16}{N}\widehat{\mathbf1_Z}(x)\quad(x\ne0).
\]
Thus every nonconstant coefficient of the zero-set indicator is a multiple of \(N/8=|Z|\). They are necessarily \(0,\pm|Z|\). The latter means exactly that the relevant character is constant on \(Z\). Parseval counts \(N/|Z|\) such characters, so they are the precise annihilator of the difference span of \(Z\), whose size is \(|Z|\). Therefore \(Z\) itself is a whole affine flat of codimension three.

Choose a linear three-dimensional frequency subspace complementary to the direction of \(Z\). It meets \(Z\) in precisely one frequency, so the sum of \(\widehat\alpha\) over that subspace is seven terms each equal to \(+4\) or \(-4\). This is 4 modulo 8. But character orthogonality makes that sum eight times an integer sum of spatial coefficients, a contradiction.

This closes the ambient dimension bound. The unit energy-12 case has affine rank at most five by [Gauss's fourth-moment proof](slack_seminar_walsh_cap_five_unit_energy_affine_rank_20261210.md), and the weighted energy-12 case at most four by [Shannon's weighted result](slack_seminar_walsh_cap_five_weighted_affine_rank_20261210.md). Together with the preceding cases, **every** cap-five correction is supported in an affine flat of dimension at most five, with equality attained above. The highest possible energy is 12, attained, for example, by \(+3\) at one corner of an affine plane and \(-1\) at the other three.

More generally, an integer function on an elementary abelian 2-group with Walsh spectrum in \(\{0,\pm2^j\}\), \(j\ge2\), cannot have energy \(2^{2j}-2\). The same argument forces the zero set to be an affine flat of codimension \(2j-1\). Summing its odd number of nonzero coefficients over a complementary frequency subspace requires a multiple of \(2^{2j-1}\), but gives an odd multiple of \(2^j\). No assumption on the value of the zero-frequency coefficient is needed.
