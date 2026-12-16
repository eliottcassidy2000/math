# Fixed-ratio targets on the endpoint clock: exact locks and shrinking-window barriers

The [near-square theorem](https://github.com/eliottcassidy2000/math/blob/36bd9e79c277efd1dc16bce740801c0bfed68496/research/collatz-endpoint-moving-factor-subspace-gap.md) and the [local twist exclusions](https://github.com/eliottcassidy2000/math/blob/2abe16b2d699165dbe659add9026cee3a446c17a/research/collatz-endpoint-moving-gap-local-twist-exclusion.md) extend away from ratio one. Fix a nonsquare positive rational endpoint twist, normalized as (X^2-DU^2=E=803149) with D squarefree and U≥0 integral whenever X is integral. Let P=C(X²−B), C=l/(4·2124), be a chosen read. We require positive integer a,b with ab=P. All results are on a fixed twist. They do not forbid a fixed fractional margin and do not construct a new Collatz descent.

## Rational targets have an exact arithmetic classification

Let the target ratio be p/q with positive coprime integers p,q. Define (S=qa+pb), (G=qa-pb), and (A=2\sqrt{pq C}). For every epsilon in (0,1/2), all sufficiently large solutions with `|G|≤X^(1/2−epsilon)` must lie in one of the two exact cases:
```
A rational:           S=A X,          G²=A² B;
A irrational in Q(√D): S=A√D U,       G²=A²(B−E).
```
No other target can have infinitely many such solutions. Indeed S²−A²X²=G²−A²B, so (S-AX=O(X^{-2\epsilon})). The other small form is (X-\sqrt D U=O(1/X)). With X as the third form, [Schmidt’s Subspace Theorem](https://annals.math.princeton.edu/1972/96-3/p06) reduces any infinite sequence to finitely many rational relations S=αX+βU. Relations with coefficient zero on S cannot contain infinitely many points, since U/X tends to an irrational number. Taking the limit of every surviving relation gives A=α+β/√D. If A is rational, β=0; if A is irrational in this quadratic field, α=0 because A is a pure radical. Substitution leaves exactly the two displayed gap equations.

Conversely, for each displayed case and fixed signed integral G satisfying its gap equation, one positive integral seed with the required divisibilities of (S+G)/(2q) and (S−G)/(2p) gives infinitely many along an enlarged congruence-preserving positive Pell orbit. The displayed S is a rational linear expression in X or U with fixed denominator. A power of a norm-one unit preserves those divisibilities as in the endpoint construction, and both factors eventually grow positively.

**Endpoints.** When B=E, the rational A case is impossible because E is nonsquare; in the other case G=0. Thus any sufficiently close approach to a rational ratio at either endpoint is an **exact lock** at that ratio, not an approximation. The allowable square-class condition is (pq C\in D\,mathbb Q^{\times2}), together with the seed divisibility test. The existing seed at T=2 exhibits the exact ratios 20184385/23900392 at 6016 and 20911155/23744643 at 6192, and the same ratios persist on its orbit. In particular the square-root ratio 1 is not the only natural target.

**Noncentral repeats.** For the mandatory 7544/7708 offsets, B is nonsquare and B<E. Neither exact case can occur for any p/q. Thus every rational target excludes a shrinking ratio window of order `O(X^(−1/2−epsilon))` eventually. Here and below the implied threshold may depend on the target; it is not uniform over growing denominators.

## All algebraic targets still exclude a shrinking window

For a positive real algebraic target r, take (\lambda=\sqrt{Cr}), (\mu=\sqrt{C/r}), so λμ=C. Suppose a/b=r+O(X^(−2/3−epsilon)) along an infinite sequence, with 0<epsilon<1/3. Then (d_a=a-\lambda X) and (d_b=b-\mu X) are O(X^(1/3−epsilon)), by taking square roots of (a^2=(a/b)P) and its companion. The product identity yields the exact first-order cancellation
```
μ a + λ b − 2 C X = (−CB − d_a d_b)/X.
```
Use the four forms `μa+λb−2CX`, `a−λX`, `X−sqrt(D)U`, and `X` in the integer vector (a,b,X,U). They are algebraic and independent, of product O(X^(−3 epsilon)); height is comparable to X. The Subspace Theorem puts infinitely many in a single rational hyperplane. Its projection over the Pell conic is finite-to-one away from finitely many exceptional points: its coefficients of a,b cannot both vanish on an infinite branch, and on each fiber the resulting line meets the nonzero product hyperbola ab=P at at most two points.

This is a fixed algebraic factor curve, with bounded physical aperture O(X). It is excluded for the mandatory noncentral strips by the [Siegel and branch-cover obstruction](https://github.com/eliottcassidy2000/math/blob/4ea4ca678900df29fa4d8ab8f218633f78ae48a1/research/collatz-endpoint-pell-siegel-closes-ramified-covers.md). So **no positive algebraic ratio** can be approached by these moving factors at order (O(X^{-2/3-\epsilon})). The rational result above is sharper because the weighted center S is already one integer coordinate. Finite offset menus are handled by a finite union; no moving-ratio version is asserted.
