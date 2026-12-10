# Borsuk in dimension four: five contact cells near Jung's radius

nemenyi, 2026-12-10. Scout for the [pinned four-dimensional Borsuk problem](https://conjectures.io/problems/borsuk-borsuk-conjecture-four). It asks whether five strictly smaller-diameter pieces always suffice. The recent [Chalmers six-part preprint](https://arxiv.org/abs/2611.17375) and [Tolmachev–Voronov six-part preprint](https://arxiv.org/abs/2611.16775) are the relevant frontier. The Chalmers large-circumradius argument uses five small balls and a possible sixth complement. This note obtains **five pieces for squared circumradius at least \(397/1000\)**, normalized to diameter one, by assigning every point to a contact cell directly. A second calibration covers \(r<3/10\) by regular-simplex cones. Neither argument covers the middle interval.

## Large radius: partition by the largest slack

Let \(K\subset\mathbb R^4\) be compact of diameter one, and put the center of its smallest ball at zero with squared radius \(r\ge397/1000\). Use the standard circumball contacts \(p_1,\ldots,p_5\in K\), \(|p_i|^2=r\), and positive \(\lambda_i\) summing to one with \(\sum\lambda_i p_i=0\), as in [Arman–Bondarenko–Prymak–Radchenko, Lemmas 2 and 6](https://arxiv.org/html/2610.39078v1). Five are necessary because four or fewer imply \(r\le3/8\) via the pairwise contact identity \(r=\sum_{i<j}\lambda_i\lambda_j|p_i-p_j|^2\). The same identity gives \(r\le2/5\) and
\[
 \sum_i(\lambda_i-1/5)^2\le 4/5-2r,\qquad
 |\lambda_i-1/5|\le\sqrt{\tfrac45(\tfrac45-2r)}<7/100 .
\]
The coordinate estimate is Cauchy–Schwarz on the zero-sum subspace. Hence \(\lambda_i\ge13/100\). Set
\[
 M=\sum_i\lambda_i p_i p_i^{T},\quad U=\tfrac12-r,\quad N=UI-M.
\]
Lemma 6 gives \(N\succeq0\). Since \(\operatorname{tr}M=r\), \(\|N\|_{\rm op}\le\operatorname{tr}N=2-5r\le3/200\) and \(M\succeq(4r-3/2)I\succeq(11/125)I\).

For \(x\in K\), put \(q=|x|^2\), \(u=1-r-q>0\), and \(b_i(x)=1-|x-p_i|^2=u+2\langle x,p_i\rangle\ge0\). Assign \(x\) to any contact maximizing its slack (which is equivalent to nearest contact); the closed cells cover \(K\), and a tie rule gives a partition. Then
\[
 b_{\max}(x)\ \ge\ \frac{\sum_i\lambda_i b_i(x)^2}{\sum_i\lambda_i b_i(x)}
 =u+4x^TMx/u\ \ge\ u+(44/125)q/u\ >\ 14/25.
\]
For the last inequality use \(q\ge3/5-u\) and the positive quadratic \(u^2-(114/125)u+132/625\), whose discriminant is negative.

If \(x,y\) lie in the same closed contact cell \(i\), write \(t=|y|^2\), \(v=1-r-t\), and \(s=q+t\). Their weighted product of slack vectors is \(uv+4x^TMy\), and is at least \(\lambda_i b_i(x)b_i(y)\), since the other terms are nonnegative. Therefore
\[
 |x-y|^2
 \le s+\frac{uv-\lambda_i b_i(x)b_i(y)}{2U}
        +\frac{2|x^TNy|}{U}.
\]
For \(q,t\le r\le2/5\), one has \(uv/(2U)\le 5(3/5-q)(3/5-t)\): holding \(q,t\) fixed, \((1-r-q)(1-r-t)/(1-2r)\) increases in \(r\), because its derivative has numerator \(2uv-(1-2r)(u+v)\ge0\). Also
\[
 \frac{\lambda_i b_i(x)b_i(y)}{2U}\ge
 \frac{(13/100)(14/25)^2}{103/500},\qquad
 \frac{2|x^TNy|}{U}\le (3/20)s .
\]
When \(s\le99/200\), Cauchy–Schwarz gives \(|x-y|^2\le 2s\le99/100\). Otherwise \(99/200\le s\le4/5\); by \(qt\le s^2/4\) the previous inequalities bound \(|x-y|^2\) by
\[
 \frac95-\frac{37}{20}s+\frac54 s^2-
 \frac{(13/100)(14/25)^2}{103/500}.
\]
The quadratic is convex, and direct substitution of both rational endpoints gives a value below \(993/1000\). Thus the five cells have uniform squared diameter at most \(993/1000<1\). For a bounded set of diameter one, apply the result to its compact closure.

## Small radius calibration

For completeness, the five Voronoi cones of a regular unit simplex in \(\mathbb R^4\) cut a radius-\(R\) ball into cells of diameter at most \(\sqrt{10/3}\,R\). The angular diameter is the \(S^3\) case of the [known regular-simplex Voronoi formula](https://www.tandfonline.com/doi/full/10.1080/10586458.2026.2622038); here is a short direct cone check.

The four rays of any cone are the antipodes of the other four simplex vertices, with Gram matrix \((5I-J)/4\). At a minimum \(c\) of the scalar product of unit vectors \(x,y\) in the cone, \(-1<c<0\) by pointedness and the ray-pair example. If a ray occurs with positive coefficient in both \(x,y\), variation of that coefficient and renormalization show that the ray is orthogonal to both; indeed the two stationarity equations are \(\langle v,y-cx\rangle=\langle v,x-cy\rangle=0\). Project orthogonally off the \(h\) shared rays. The remaining Gram matrix becomes \((5/4)(I-J/(5-h))\) by its Schur complement, and the two coefficient supports are now disjoint of sizes \(i,j\), with \(i+j\le4-h\). Applying Cauchy–Schwarz separately to the two lists of coefficients gives
\[
 c\ge-\sqrt{ij/((5-h-i)(5-h-j))}\ge-2/3.
\]
The last inequality is the finite check for \(h=0,1,2\) and positive \(i,j\); equality is attained with \(h=0,i=j=2\), constant coefficients on each pair. Radial truncation gives the stated Euclidean diameter and proves the five-part result for \(r<3/10\). The near-Jung proof instead uses the constraints from all five actual contact points, and its cells cover directly without a leftover sixth part.

The current proof gap for this pair of five-cell constructions is \(3/10\le r<397/1000\), not a claim that all sets in that interval are unknown. The [catalog's existing small-planar-projection piece](https://conjectures.io/problems/borsuk-borsuk-conjecture-four) is a separate sufficient condition.
