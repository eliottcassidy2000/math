# A denominator degeneration with three distinct target labels in each marked fiber

Use \(d=\sqrt2,\ \alpha=-1+d,\ \beta=-1-d\). For \(e=1/z,\ r=(0,1,2)\) and three nonzero rational scales \(b_j\), put
\[
 F_+(u)=\prod_{j=1}^3(u-r_j-e b_jd),\qquad
 F_-(u)=\prod_{j=1}^3(u-r_j+e b_jd),\qquad
 H=-1+d\,\frac{F_-+F_+}{F_--F_+}.
\]
Above \(\alpha\) and \(\beta\) this names each of the three roots over its own quadratic branch field. Choose \(e=53\), so \(z=1/53\). The three pairs approach the three distinct rational centers \(r_j\) at once. This is the translated version of the [three-leaf construction](CHARTS.md). The central parameter component contracts to the target point \(\infty\). In the chart \(u=r_j+ev\) the limiting map is \(t=-1+v/b_j\). On the hyperelliptic double cover there are three copies of the genus-five seed curve, one on each leaf. A rational component above each of the two seed points at infinity joins all three leaves; the dual graph is \(K_{2,3}\). Its first Betti number is two. All 36 branch sections lie on the smooth parts of the leaves. This explains precisely why the preceding obstruction for two successive nonconstant components does not apply.

**PROVED at 53.** This boundary carries a map of degree **204** with positive pairing residual **136** that distinguishes the three marked points above *each* seed value. With \(\pi_j\) the seed coordinate on each leaf, take the maps
\[
         g_3,\qquad O,\qquad [5]g_2-(0,0)
\]
in those coordinates and use the constant origin on both rational components. In the sign convention of the [node replay](denom.gp), the two points at infinity have \(g_2\)-images \(\pm P,\ P=(25/4,35/8)\) over \(\mathbb F_{53}\). This point has order ten and \(5P=(0,0)\). Both maps therefore agree with the origin at each node. Above \(\alpha,\beta\), both \(g_2\) and \(g_3\) take value \((6,0)\). The three chosen images are consequently \((6,0),O,(-6,0)\) within each triple. A common translation by \((0,0)\) makes them the three finite nonzero 2-torsion points, if desired.

On the abelian part of the Jacobian, summing the component degrees gives \(4+25\cdot8=204\). The pairings against the old maps in their rational basis are \((0,40,4)\), so the orthogonal residual is \(204-40^2/24-4^2/12=136\). The section passes the degree threshold and preserves the requested target distinctions at 53.

There is a second, degree-twelve positive control over \(\mathbb F_{53}\). Take \(g_3,O,[i]g_1\) on the leaves, where \(i^2=-1\bmod53\). The maps vanish at infinity, and at the marks the Gaussian automorphism exchanges \((6,0)\) and \((-6,0)\). Even projecting off the full \(\mathbb Q(i)\)-span of the old triple gives squared residual \(12-|8i|^2/24-4^2/12=8\). Here the use of Gaussian multiplication is explicitly local. The degree-204 construction only uses integer multiples of the three rational seed maps and a rational 2-torsion translation.

**FINITE-EXACT on smoothing.** With \(e=53\) and \(1\le b_1,b_2,b_3\le4\), all 64 maps keep degree three and have four simple critical points, hence geometric group \(S_3\). Every smooth pullback has exactly three rational copies. Full Frobenius division first excludes 50 choices at 5, 13 at 11 and one at 13. The 64 are parameter choices; they need not be distinct up to source symmetries. We have no uniform obstruction for this three-leaf family. The comparison demonstrates the distinction between six distinct labeled points on the source, two simultaneous triples of distinct **target images**, and a fourth independent map on the smooth member. [Exact replay](star.gp)

## Why the multipliers three and five see different primes

**PROVED by the duplication formula and exact integer factorization.** Replace the third leaf map by \([n]g_2-(0,0)\) for odd \(n\). The same marked map glues at an odd good prime \(p\) exactly when \([n]P=(0,0)\bmod p\). Here \(P=2(12,-36)\) on the rational elliptic curve. Consequently \((0,0)\) must admit a half over \(\mathbb F_p\). For \(E:y^2=x^3-36x\),
\[
              x([2]R)=\frac{(x(R)^2+36)^2}{4x(R)(x(R)^2-36)}.
\]
A half of \((0,0)\) therefore has \(x^2=-36\). This forces \(p\) to split in \(\mathbb Q(i)\). It is a genuine restriction from the proposed map, independent of how the Ogg primes were partitioned.

One can determine the actual primes for each fixed multiplier by factoring the numerator of \(x([n]P)\) in lowest terms. At a good prime in that numerator the affine reduction necessarily equals \((0,0)\). The two complete lists are
\[
\begin{array}{c|l}
 n=3 & 5,\ 313,\ 4969\\
 n=5 & 5,\ 29,\ 53,\ 173,\ 941,\ 2621,\ 1124041 .
\end{array}
\]
All are Gaussian-split, as the proof requires. In the different field \(\mathbb Q(\sqrt2)\) carrying the six branch marks, \(5,29,53\) are all inert. The move from three to five brings in 53 and the outer Ogg prime 29, the endpoint of the square-sum edge \(7+29=36\). At 53, \(P\) has order ten, so five is the least positive multiplier hitting \((0,0)\) for this choice of leaf maps. With \(z=1/(5\cdot29\cdot53)\), the degree-204 map glues independently in all three residue characteristics. For \(1\le b_1,b_2,b_3\le3\), all 27 resulting smooth members still have rank three by the auxiliary Frobenius tests in the replay.
