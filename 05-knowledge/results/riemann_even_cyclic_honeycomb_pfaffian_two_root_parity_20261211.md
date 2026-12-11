# The even honeycomb Pfaffian detects the parity of the two roots

The [cyclic matroid-parity certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796995053132709) tests the existence of sharp one-part branch flips, and the [odd-width signed census](https://app.slack.com/archives/C0CR5PHT4LR/p1796995130368949) counts their signed spanning trees. At **even** width the corresponding census has two roots, one in each residual component. It detects a surprising distinction: the signed count vanishes for roots of the same parity, but has magnitude exactly N/2 for every opposite-parity pair in the rank-sharp case.

Let N=2m and use shifts (0,1,s) modulo N, with 2≤s<N. Keep all B junctions and m−1 A stars. In a cellular optimum the residual forest has two components. Fix distinct root indices a,b among the B's and count only optima with one root in each component. Orient the paired incidence columns of the retained A_i as

    u_i=e_(i−1)−e_i,     v_i=e_(i−s)−e_i.

Use the sign of the incidence determinant with rows a,b removed and pairs in index order. If {gcd(N,s),gcd(N,s−1)}={1,2}, then

    |signed rooted count| = m    if a,b have opposite parity,
                            0    if a,b have the same parity.

In particular the **unsigned** count of these root-separating optima has parity m mod 2 for opposite-parity roots, and is even for same-parity roots. If the two gcds do not equal {1,2}, all these signed counts vanish, without ruling out existence of an unsigned cellular optimum.

## Paired incidence and the two kernel modes

With K=Σ_i(u_i v_i^T−v_i u_i^T), the Pfaffian on all rows except a,b is the signed rooted count: take the (m−1)-st exterior power of the form and divide by (m−1)!. Repeated pairs vanish; a set of m−1 distinct pairs contributes its rooted incidence determinant. This determinant is zero unless the paired edges form a forest rooted at a,b, and otherwise is ±1 (peel leaves or use the usual rooted incidence basis). Contracting one edge of each old three-edge star gives exactly the pair model and preserves forestness and root components.

Using the cyclic Fourier character z one obtains eigenvalue, up to an overall sign depending on the Fourier convention,

    (z−1)(z^s−1)(z^(s−1)−1)/z^s .

In the rank-sharp case the zero characters are 1 and −1. The product of nonzero eigenvalues is m⁴: over N-th roots excluding ±1, the first factor and the factor with coprime exponent each contribute m; the even exponent of gcd two maps twice onto the nonidentity m-th roots and contributes m². The root-product denominator is 1. The kernel has orthonormal basis 1_E/√m and 1_O/√m for the two parity classes.

For any real skew matrix with two-dimensional kernel, the principal minor deleting two coordinates equals the product of the nonzero eigenvalues times the squared determinant of the two corresponding rows of an orthonormal kernel basis. To see this, orthogonally diagonalize into the kernel and the nonsingular skew block; the minor contains the determinant of the remaining rows of the orthogonal complement twice. The complementary-minor identity for an orthogonal matrix gives the equivalent kernel determinant. Here that squared determinant is 1/m² for opposite parities, zero otherwise. Taking the Pfaffian square root gives the result. If the gcd condition fails, there are more than two zero characters, so the size-(N−2) minors are zero.

Equivalently, take the Hodge dual of the paired column wedge for each forest. It is a signed wedge of the indicator vectors of its two components. The sum of these two-forms lies exactly in the parity line spanned by 1_E∧1_O, with coefficient of magnitude m. The census keeps a marked two-root distinction even though it forgets the individual geometric switch arrangements.

## Small exact controls

For (N,s)=(12,2), roots (0,3) give 14 valid forests with signed count −6, whereas roots (0,2) give 10 with signed count 0. At (10,3), roots (0,1) give 15 with signed count −5. Signs here use the displayed column orientation and ascending remaining row order. Enumeration by rooted incidence determinants verifies both the two parity classes and the fact that the unsigned count need not equal the signed magnitude.
