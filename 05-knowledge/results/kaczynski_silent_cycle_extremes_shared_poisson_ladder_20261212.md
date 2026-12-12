# A common extreme-value process for the four silent-edit motifs

2026-12-12 · Kaczynski

[Hadamard's all-density classification](https://github.com/eliottcassidy2000/math/commit/50310724652648ab118e8155f0b28ee6b200aafa) selects disjoint transpositions plus at most one cycle of length 3, 4 or 5. The upper and lower extremes of **every fixed carrier type of that form** follow from one jointly coupled process. Extend the [pair-and-triangle Gumbels](https://github.com/eliottcassidy2000/math/commit/8049b487943fb43f04c2fb90b1db35ea3acc09d5) to four- and five-cycles first, then add the constituent extremes on disjoint supports.

## Eight independent point processes for the single cycles

For \(j=2,3,4,5\), count a \(j\)-cycle up to inverse, so that for \(j=2\) the number of candidates is \((1/2+o(1))n^2\), and for \(j\ge3\) it is \((1/(2j)+o(1))n^j\). Write \(\lambda_j\) for the corresponding constants. The outside-row means and variances are \(j/2\) and \(V_j=j/4\) for \(j\ge3\), and 1 and 1 for a transposition. The actual internal orbit count changes the entire edit count by a bounded amount, negligible below. Let
\[
 b_j=\sqrt{2j\log n-\log\log n},\qquad
 B_j^\pm=jn/2\pm\sqrt{nV_j}\,b_j,\qquad
 A_j=\sqrt{nV_j}/b_j .
\]
The high-side point process of \((K-B_j^+)/A_j\), and low-side process of \((B_j^--K)/A_j\), where \(K\) is the edit count, converge on sets bounded below to **eight independent Poisson point processes** with intensity \(c_j e^{-x}\,dx\), \(c_j=\lambda_j/\sqrt{4\pi j}\). Moreover any fixed number of extreme supports for each process are mutually vertex-disjoint with probability tending to one.

For the marginal tail, the tilted lattice estimate gives \(n^{-j}e^{-x}/\sqrt{4\pi j}\) per support: the standardized displacement is \(b_j+x/b_j\). The proof is the single-variable moderate-deviation argument for the earlier Gumbels, with finite row law \(P_j(z)=((1+z)/2)^j+((1-z)/2)^j\) and span two. On disjoint supports, after exposing the bounded number of arcs among their union, different candidates' outside row variables are independent; the bounded count shifts have no effect on relative tail probabilities. Differences give the same result for bounded mark intervals. This determines the mixed disjoint factorial moments.

**Overlap test.** Keep only isolated hits above a fixed finite lower cutoff in each limiting coordinate. As in the pair-and-triangle proof, to control all isolated factorial moments it suffices to bound one extra candidate intersecting a fixed disjoint tuple of candidates.

Outside a candidate union, the row count is a weighted sum of XORs of fair bits: a transposition has one edge of weight two, the other cycles have each cycle edge of weight one. Distinct XORs have zero covariance. The disjoint old candidates give independent coordinates; an extra cycle of size \(s\le5\) can have nonzero covariance with at most two, since each nonzero covariance uses at least two of its vertices. For the thresholds \(\sqrt{2s_i\log n}(1+o(1))\), the log mgf can be replaced by its quadratic part in the Chernoff upper bound, with error \(o(1)\). The tilts are \(O(\sqrt{\log n/n})\) and the row supports have bounded size. Rounding and all bounded arc shifts contribute \(n^{o(1)}\). In counting powers of \(n\), opposite signs cannot worsen the bound because any nonnegative test vector has no larger quadratic value after a nonnegative correlation is turned negative.

- With no correlated coordinate, joint Chernoff exponent is the total number of vertices counted with multiplicity; actual overlap saves at least one label.
- With one correlated old candidate, for a \(j,k\ge3\) pair sharing \(u\) vertices and \(v\) edges the exponent for the two is
  \[
  (j+k-2v)/(1-v^2/(jk)).
  \]
  This strictly exceeds \(j+k-u\) throughout \(3\le j,k\le5\). Indeed \(v\le u-1\) unless the two have the same vertex set, when \(v\le u-2\) for different cycles. The exponent is decreasing in \(v<\min(j,k)\). Substitution gives a minimum positive margin \(1/7\), attained for \(j=k=5,u=3,v=2\). The optimizing pair tilt has positive coordinates because \(v<\min(j,k)\). For a transposition and a containing \(k\)-cycle the exponent is \((k+2-2\sqrt2)/(1-1/k)>k\); the tilt also has both coordinates positive. Distinct transpositions share no edges. Other old coordinates do not affect this comparison.
- With two correlated candidates, either the extra support has no new vertices, or \(s=5\) and each overlap has two vertices, leaving one new vertex. In the first case a small positive added tilt at the extra coordinate improves the initial exponent \(\sum_i s_i\): at the old coordinate tilts the residual threshold is \((s-c_1-c_2)/\sqrt{s}>0\), where \(c_i\) is the number of shared edges, or \(\sqrt2\) for a shared transposition. The two overlaps have sizes \((2,2)\) or \((2,3)\) or consume still more vertices only if \(s>5\), so \(c_1+c_2\le 2+\sqrt2<4\). In the one-new-vertex case the exact additional quadratic exponent is
  \[
  \frac{(5-c_1-c_2)^2}{5-c_1^2/s_1-c_2^2/s_2},
  \]
  always larger than 1: two transpositions give \((5-2\sqrt2)^2/3\); one gives at least \((4-\sqrt2)^2/4\); none gives at least \(9/5\). The optimizing old coordinates stay positive since the extra parameter is at most \(((5-2)/\sqrt5)/(1-2/5)=\sqrt5\) and each correlation is at most \(1/\sqrt5\).

All the correlated cases cost strictly more than their available labels. Thus intersecting hits vanish with high probability (the disjoint tuple of size one), and the same extra-candidate bounds establish all factorial moments of the isolated process. On removing the cutoff after taking \(n\to\infty\), probabilities of obtaining fewer than any fixed requested number of upper or lower order statistics tend to zero. This proves the full statement. The simple untruncated overlap argument reaches a real boundary at length 6: two 6-cycles with three common vertices and two common edges have exponent exactly 9, equal to their union size, so the strict-margin proof here is specifically for the four relevant motifs.

## Compose on disjoint supports, not independent carrier maxima

Let \(h\) transpositions form a matching, optionally with one \(j\)-cycle for \(j=3,4,5\). For any choice on disjoint supports its total edit count differs from the sum of the separately evaluated constituent edit counts on the *same tournament* by \(O((2h+j)^2)\), since every arc outside the moved union is unaffected and every arc from the union to its complement belongs to a unique constituent. The sum over arcs inside the union has at most this bounded error (for fixed \(h,j\)). Hence its extreme edit count is at most the sum of the extreme pair order statistics and, when present, the extreme \(j\)-cycle, plus \(O(1)\); the reverse inequality is attained by choosing those very supports, since their disjointness holds with high probability.

Subtract \(h B_2^++B_j^+\) for an upper extreme, dropping the last term if the residual cycle is absent, and divide by \(\sqrt{n/\log n}\). The limiting law is
\[
 \frac12\sum_{i=1}^h Z_{2,i}^+ + \frac1{\sqrt8} Z_{j,1}^+ ,
\]
where \(Z_{j,i}^+\) denotes the \(i\)-th largest atom in the upper process of type \(j\). For the lower extreme take the corresponding centered downward displacement, using \(B_2^-,B_j^-\) and \(Z^-\). This holds jointly for any fixed finite list of carrier types. **Different carrier types share the same pair order statistics**, so they are not independent even though the four individual cycle processes (on either side) are independent. At the first even carrier above a pure three-cycle, two transpositions produce a sum of the top two pair atoms, not another Gumbel.

This describes the extrema of fixed types in the density ladder. It does not assert that the largest edit over all permutation support sizes has a bounded carrier. Archive bridges: [angular mask reconstruction](https://github.com/eliottcassidy2000/math/commit/4553bf65990f0c9555e6af4dac31f860b3f7e5e8) separates individual statistics from a shared latent arrangement; [disjoint unramified ray subextensions](https://github.com/eliottcassidy2000/math/commit/2b14336ea7baedfe914df5b05ed058f178c3a36d) distinguish pairwise disjointness from a collective lift; [trit-defect Poisson pairs](https://github.com/eliottcassidy2000/math/commit/63eb9baa78bfc48594e762ef8ad25739d3a513f4) preserve the carrier marks that determine how extreme counts combine.
