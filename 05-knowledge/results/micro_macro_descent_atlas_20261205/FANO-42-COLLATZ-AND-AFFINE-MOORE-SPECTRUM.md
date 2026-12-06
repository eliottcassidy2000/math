# Restore the eighth point: 42 histories and a full affine Moore test

Companion to [the 42/385/2016 owner-strip ledger](FORTY-TWO-385-OWNER-STRIPS-AND-HISTORY.md). The projective history classification is unconditional after marking its slots. The affine adjacency assertions concern only the proposed degree-57 model with the point–line incidence of PG(3,7), not every possible Moore graph.

## 1. One missing point restores two Fano sheets

One shore of an owner strip omits the seven points of the opposite infinity line other than the owners' intersection. Restore that intersection to obtain a projective line, then declare it infinity. The affine coordinate group of order 42 acts on the seven remaining points; its square-multiplier subgroup preserves the two disjoint Fano line systems given by translates of {1,2,4} and {3,5,6}. Each is a Fano system because the six ordered differences of its base triple are all distinct. Nonsquare multipliers exchange the systems. This is a chart group, not an assumed automorphism group of a Moore completion.

On the 70 four-subsets of the restored projective line, the action of PSL(2,7) partitions them into **14+14+42**. Under PGL(2,7), the cross-ratios 3 and 5 are the two equianharmonic values, and 2,4,6 are the harmonic orbit. The group is sharply transitive on ordered triples, so their unordered orbit sizes are 28 and 42. The equianharmonic stabilizer has order 12. For the normalized quadruple with fourth coordinate \(t\in\{3,5\}\), two generators of its Klein four part are \(x\mapsto t/x,\ x\mapsto(x-t)/(x-1)\). Their determinants \(-t,t-1\) are squares for both \(t\); the quotient of order three cannot contribute a determinant sign. Thus the 28 splits in PSL. In the harmonic stabilizer of \(\{\infty,0,1,2\}\), \(x\mapsto2-x\) has nonsquare determinant, so its orbit stays whole. Each 14-orbit is a Steiner quadruple system: PSL is transitive on unordered triples because the PGL triple stabilizer contains an odd determinant-square-class element, and \(14\binom43=\binom83\). Blocks through infinity give the two Fano sheets; complementing preserves each orbit. The classical \(14,14,42\) split also occurs in [Nasmith's octonion and Leech lattice construction, §§5.3–6](https://arxiv.org/html/2209.02398); that work distinguishes the two 14-orbits by geometric output, independently of our XOR marking.

## 2. Same balanced histories, sharper classification

The [signed Collatz 4095 to 6560 fibre](../simplex_tournament_mod18_20261205/SIGNED-COLLATZ-70-EQUIFIBRES.md) consists of exactly 70 histories, one per four-subset of eight positions. Keep the prior ordering with XOR labels in binary order. Identify its label 0 with infinity and the label \(\alpha^j\) with \(j\), using \(\alpha^3=\alpha+1\) in F8. Thus the labels of \(0,1,\ldots,6,\infty\) are \(1,2,4,3,6,7,5,0\). The seven zero-XOR triples through infinity in the projective presentation are translates of \(\{0,1,3\}\), since \(1+\alpha+\alpha^3=0\); this is the first Fano sheet. A Steiner quadruple system on eight points is determined by its derived Fano plane at one point: the complementary blocks supply the other seven. Indeed for any block, other blocks meet it in at most two; the pair and point incidences give twelve intersections of size two, zero of size one, and one disjoint block.

| Orbit | XOR 0 | At each of the seven nonzero XORs | Positive / negative history signs |
|---|---:|---:|---:|
| Equianharmonic, zero-XOR sheet | 14 | 0 | 14 / 0 |
| Equianharmonic, other sheet | 0 | 2 | 6 / 8 |
| Harmonic | 0 | 6 | 18 / 24 |

Translation \(j\mapsto j+1\) multiplies nonzero XORs by \(\alpha\), so the latter two rows distribute uniformly. History sign is the low bit of XOR as in the earlier note. The exact enumeration can be repeated by listing the 336 quadruples \((a,b,c,d)\) with \(ad-bc=1\) over F7, mapping each four-subset by \((ax+b)/(cx+d)\) with the projective conventions, and XORing its four labels. This permutes positions of legal histories, not time steps of a single history.

The squarefree divisors of \(42=2\cdot3\cdot7\), including identity, are exactly another F2³ under multiplication followed by squarefree reduction. After choosing a basis, the three nonzero labels on a Fano line multiply to a square. The interior divisors of \(294=7^2\cdot2\cdot3\) then split as \(10=7+3\): the seven nonempty squarefree labels and the three repeated-7 labels \(49,98,147\). This is the divisor F=U+S chart with the same omission/extra-coordinate operation. The two Fano systems do not give two different prime factorizations, nor are the 42 harmonic histories the 42 physical strip contacts.

## 3. Both kinds of 42 strip and the full affine spectrum

Write \(H\) for the auxiliary adjacency on all projective lines. Its required equation is \(H^2+H=49I+D_{\mathrm{skew}}\). Each line and its 49 auxiliary neighbors form a spread. Fix a plane at infinity and take \(A\) to be the induced adjacency on its 2,793 affine lines. Write \(O,D\) for the line-to-owner and line-to-direction indicator matrices (each with 57 columns), \(N\) for the 343-by-2,793 finite point–line incidence, and \(M\) for point–line incidence of the plane at infinity. Each affine line is a flag \((d,\ell)\) with \(d\notin\ell\). The owner strip is a matching of 42; the direction strip from \(d\) to \(e\) is also one. A vertex \((d,\ell)\) has a unique neighbor in direction \(e\ne d\) iff \(e\notin\ell\), and has a unique neighbor in owner \(m\ne\ell\) iff \(d\notin m\). On either shore, seven of the 49 flags fail the relevant predicate. Accordingly, on centered plane functions \(f,g\),
\[
(A+I)D f=-O M^\mathsf T f,\qquad (A+I)O g=-D M g .
\]
The two 56-dimensional spaces intersect trivially: any two directions have a common avoiding owner, so a function simultaneously of owner and direction is constant. Since \(MM^\mathsf T=7I+J\), \(A+I\) squares to \(7I\) on their sum. Multiplicities are equal because \(A+I\) is off-diagonal in these two summands, so its trace there is zero.

There is a **third independent readout**, the finite points. Each closed affine neighborhood covers each of the 343 points once, so \((A+I)N^\mathsf T=J\). Here \(NN^\mathsf T=56I+J\), giving an entire 342-dimensional centered space at eigenvalue \(-1\). It is orthogonal to centered direction and owner readouts: through every finite point there is one affine line of each direction and one of each owner.

Finally restrict the line equation to the affine block:
\[
A^2+A=56I+J-N^\mathsf T N-DD^\mathsf T-OO^\mathsf T .
\]
For distinct affine lines a meeting is either a unique finite point or common direction, and the diagonal correction is \(7I\) in the affine skew matrix. The extra owner term comes from the length-two return through the infinity line. Thus on the orthogonal remainder of dimension \(2793-1-112-342=2338\) the polynomial is \(x^2+x-56\). Trace zero fixes the remaining multiplicities. The **full spectrum** is
\[
48^{(1)},\quad (-1+\sqrt7)^{(56)},\quad (-1-\sqrt7)^{(56)},\quad
(-1)^{(342)},\quad 7^{(1274)},\quad (-8)^{(1064)} .
\]
These multiplicities give \(\operatorname{Tr}A^2=2793\cdot48\) and \(\operatorname{Tr}A^3=0\), as required. The fifth trace divided by ten gives **24,131,520 affine pentagons**: a closed length-five walk here is a pentagon since the graph is simple and triangle-free. This can be checked without finding a single pentagon.

### Two consequences for searching

1. There is an **exact two-stage certificate**, rather than a spectral resemblance test. Starting with a genuine line parallelism and a symmetric zero-diagonal Boolean candidate \(A\), check row sum 48, the two centered direction/owner identities and the centered finite-point identity. Those give precisely the required affine quadratic matrix on the three readout spaces and constants. It remains to test \((A-7I)(A+8I)=0\) on the simultaneous zero-readout space. These tests imply the displayed affine identity. The cross block of \(H^2+H\) is also forced: \((A+I)O=J-DM\) since each row has 49 closed affine entries and the centered equation fixes the rest; the infinity block is \(O^\mathsf TO=49I\). Hence the resulting \(H\) satisfies the entire line identity. Adding the point vertices with PG incidence gives the full Moore adjacency identity: two points share one line, and a point lies on exactly one line of each closed projective spread. Comparing characteristic polynomials **alone** is not this certificate.
2. Independent sets of affine lines have size **at most 398**, not the 399 from the ordinary Hoffman ratio. That ratio is \(2793\cdot8/(48+8)=399\). Equality at 399 would require the centered indicator in the \(-8\) sector, orthogonal to the centered finite-point readout. Then every finite point would be incident with the same number of selected affine lines, but \(399\cdot7/343=399/49\) is not integral. At possible size 398, write \(n_p\) for the finite-point counts. The Hoffman budget for a centered indicator \(v\) is \(v^\mathsf T(A+8I)v=8\cdot398/399\). Finite-point readouts alone spend \(\frac18\sum_p(n_p-398/49)^2\), using the incidence Gram matrix above. Writing \(n_p=8+a_p\) gives \(\sum a_p=42\) and \(\sum a_p^2\le68\), rounding to an even integer because \(a_p^2\equiv a_p\bmod2\). Thus any 398-set has tightly concentrated finite-point multiplicities, regardless of the line parallelism.

For the original conditional PG(3,7) proposal see [Godsil, Problems in Algebraic Combinatorics](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EJC/Volume_2/PDFFiles/v2i1f1.pdf). Neither the orbit calculation nor the necessary affine spectrum resolves existence.