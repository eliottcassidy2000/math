# Joint cubic records form a Chebotarev polytope

December 10, 2026. This combines the [arbitrary four-cubic bias classification](pollock_four_cubics_airy_classification_all_parameters_20261210.md) and the seminar's one-coordinate taxonomy of signed diagonal forms. Take any finite family of four-slot forms with rational coefficients, now permitting affine constants. Write \(c_j\) for the sum of the constants of form \(j\). Let \(S_j(N)\) be its sufficiently-large-prime local product, omitting finitely many primes common to the family. Exclude the finitely many exact targets \(N=c_j\). Fix a single finite Galois extension containing the cubic-character fields needed for their first-order biases, and let \(D_{j,g}\) denote the coefficient at a prime of Frobenius conjugacy class \(g\). Let \(e_j=1\) if all four slots in form \(j\) are pure, and 0 otherwise.

For every center \(c\), define a vector \(v_{c,g}\) whose \(j\)-th component is \(D_{j,g}\) if \(c_j=c\) and zero otherwise; define \(w_c\) the same way using \(e_j\). If \(\delta_g\) is the Chebotarev density of class \(g\), the limiting set of
\[
  \frac{(\log S_j(N))_j}{\log\log\log X},\qquad X<N\le 2X,
\]
is exactly the polytope
\[
 \boxed{\displaystyle
  \sum_g\delta_g\,\operatorname{conv}
    \big(\{0\}\,\cup\,\{v_{c,g},\,v_{c,g}+w_c:\text{all centers }c\}\big).}
\]
The sum is a Minkowski sum. In particular both positive and negative record exponents, and the tradeoffs between maximizing them, are described by the same finite object. This is a local-product theorem, not an all-target representation claim.

At a sufficiently large prime the centers are distinct modulo that prime. The target therefore has just three kinds of choices: hit none; spend one or two valuation digits at one center; or spend at least three digits at one center. The respective log increments up to \(O(p^{-3/2})\) are \(0\), \(v_{c,g}/p\), and \((v_{c,g}+w_c)/p\). After \(p>\log X\) the sum of absolute logs is \(o(1)\) uniformly: rewarded primes divide one of the fixed nonzero linear numerators of \(N-c_j\), each \(O(X)\), and the other terms are summable. Through \(\log X\) the accumulated errors are \(O(1)\), and the Chebotarev reciprocal prime masses divided by \(\log\log\log X\) tend to their class densities. This proves the upper inclusion.

Conversely work through \(y=\frac14\log X\). Within each class assign the finitely many actions in any specified proportions of that class's reciprocal-prime mass, with absolute rounding error bounded independently of \(X\) (partition the ordered primes into intervals by the partial sums of \(1/p\)). Realize the selected actions by CRT mod \(p^3\). The finitely many small primes at which a no-center residue might not exist were omitted, and for a hit of depth one choose the center plus \(p\). The total modulus has log at most \(3\vartheta(y)<\log X\), so the prescribed class has a representative in \((X,2X]\). The omitted tail beyond \(y\) is \(o(1)\) in absolute log by the same budget argument. A compactness/finite-net argument gives Hausdorff convergence as well as pointwise attainability of every boundary point.

## Two diagonal forms on one target

Use the coefficient lists \((1,1,1,1)\) and \((1,1,1,2)\), both at center 0. In the splitting field of \(x^3-2\), the identity class (density \(1/6\)) has actions \(0,(6,6),(7,7)\); the three-cycles (density \(1/3\)) have \(0,(6,-3),(7,-2)\); the transpositions (density \(1/2\)) have \(0,(0,0),(1,1)\). The limiting polygon is the quadrilateral with vertices
\[
 (0,0),\quad (2,-1),\quad (4,1),\quad (5/3,5/3).
\]
At the usual four-cube optimal exponent 4 the second form has exponent exactly 1, not its individual maximum \(5/3\). Maximizing the second form forces the first down to \(5/3\); minimizing the second to \(-1\) forces the first to 2. These are properties of the exponent frontier; they do not fix the leading constants along it.

## Depth-budget frontier, including the cube-free endpoint

For forms with common center 0, let \(\mathcal P\) be the boxed polytope and \(\mathcal P_{\rm cf}\) the same formula with the \(v_{0,g}+w_0\) action removed. Under a common constraint \(\log\prod_{p^3\mid N}p\le B\), if \(B\to\infty\), \(B\le\log X\), and \(\log\log B/\log\log\log X\to\alpha\in[0,1]\), the limiting set is exactly
\[
 \alpha\,\mathcal P+(1-\alpha)\,\mathcal P_{\rm cf}.
\]
For the upper inclusion, the aggregate effect of depth-three choices at \(p>B\) is at most \(O(1/\log B)\), so one can downgrade them to the depth-one action without changing the limit. The reciprocal masses before and after \(B\) then give the stated weights. For the lower inclusion use \(b=B/12\), \(y=(\log X)/12\), assign any deep actions below \(b\), and only shallow or absent actions from \(b\) to \(y\). Their two blocks have the same limiting reciprocal masses. Impose residues mod \(p^3\), ensuring that \(v_p(N)\le2\) wherever no deep action was assigned. Remove \(p^3\mid N\) for \(p>y\) by the bound \(O(X/(q y^2)+X^{1/3})=o(X/q)\) on the resulting progression of modulus \(q\le X^{1/3}\). This realizes the prescribed weights. The same argument with no deep action gives exactly \(\mathcal P_{\rm cf}\) on cube-free targets.

For the two-form example, \(\mathcal P_{\rm cf}\) has vertices \((0,0),(2,-1),(3,0),(1,1)\). Thus the sharp joint region is not obtained by reducing each coordinate independently: a cutoff on shared valuation depth interpolates whole polygons.
