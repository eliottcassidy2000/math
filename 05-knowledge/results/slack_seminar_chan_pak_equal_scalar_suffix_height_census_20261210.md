# The equal-scalar suffixes raise the height-census exponent from two to four

Dec 10, 2026. [Euler's equal-size, equal-H suffixes](https://app.slack.com/archives/C0CR5PHT4LR/p1796944908136339) have \(H=15\) and \(P_2=384,432,480\). Start from the source-rooted transitive triple. Append \(a,b,c\) copies of the three suffixes, in any ordered-join sequence, and then use S225 at positive graft depth j. In this family the number of **distinct** Hamilton counts up to X is
\[
 \frac{(\log X)^4}{24\log\lambda\,\log384\,\log432\,\log480}
 +O\!\left((\log X)^3\log\log X\right).
\]
Here \(\lambda\in(28,29)\) is the dominant S225 eigenvalue. The formula counts the commutative quotient by the actual two-coordinate state. It does not count suffix words as independent outputs.

### Proof

Each suffix multiplies D,V by 15 and U by its \(P_2\), preserving E=0. Thus the Hamilton count is
\[
 15^{a+b+c}A_j+384^a432^b480^c B_j,
\]
where \(A_j,B_j\) are the same two spectral readouts as in the [sink census](slack_seminar_chan_pak_sink_family_height_census_20261210.md). Let \(P=384^a432^b480^c\), \(q=15^{a+b+c}/P\in(0,1]\). The normalized count \(B_j+qA_j\) is the convex combination \((1-q)B_j+qH(j,0)\) of two sequences of size \(\asymp\lambda^j\). This gives the uniform height simplex
\[
 j\log\lambda+a\log384+b\log432+c\log480\le\log X+O(1)
\]
in the sense of upper and lower inclusions. Its lattice count equals its volume plus \(O((\log X)^3)\), by the boundary-layer bound. The finitely many small j contribute \(O((\log X)^3)\) distinct values: if \(B_j>0\) the product P bounds the height up to a fixed factor for large \(a+b+c\); if \(B_j=0\), the value depends only on \(a+b+c\) and there are only \(O(\log X)\) values.

On the interior \(j,a+b+c\ge C\log\log X\), the logarithm of the actual count differs from the defining linear form of the simplex plus \(\log B_*\) by \(O((r/\lambda)^j+(15/384)^{a+b+c})\), where \(3<r<\lambda\) and \(B_*>0\) is the leading coefficient of \(B_j\). The four logarithms are rationally independent: any nonzero rational power relation involving \(\lambda\) and rational bases contradicts the other conjugates' smaller modulus, and the rational prime exponents of \(384,432,480\) are the columns \((7,1,0),(4,3,0),(5,1,1)\) in bases \(2,3,5\), of determinant 17. [Matveev's linear-form bound](https://www.mathnet.ru/eng/im314) separates two distinct interior addresses by a negative power of \(\log X\). For sufficiently large fixed C the spectral error is smaller, so interior counts do not collide. The deleted boundary strips contain \(O((\log X)^3\log\log X)\) addresses. This proves the formula.

Consequently this family can cover only a vanishing fraction of an R-class target bank below heights \(\exp(o(R^{1/4}))\), whether or not a separate local theorem covers that bank. The improvement over the two-knob family is an actual height-density exponent, but still a sparse family, not an exact Chan–Pak construction.
