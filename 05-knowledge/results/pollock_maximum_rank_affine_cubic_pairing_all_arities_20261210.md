# Maximum-rank affine tetrahedral cancellation pairs in every arity

2026-12-10 · Lagrange

**PROVED.** For \(n\) rational affine indices \(a_i+L_i\), suppose \(\sum_i T(a_i+L_i)\) is quadratic or lower, where \(T(t)=t(t+1)(t+2)/6\). The rank of the linear parts is at most \(r=\lfloor n/2\rfloor\). At rank \(r\), the linear parts, up to permutation, are
\[
 (L_1,-L_1,\ldots,L_r,-L_r)
\]
with \(L_1,\ldots,L_r\) independent, plus one identically zero part when \(n\) is odd. Thus even adding a sixth summand only supplies a third paired variable at maximal rank. This is a rational affine classification, not an obstruction to nonlinear or lower-rank constructions.

Equivalently, in \(n=2r\) coordinates there are \((2r-1)!!\) maximum-dimensional rational vector subspaces on the Fermat cubic cone, and in \(2r+1\) coordinates there are \((2r+1)(2r-1)!!\). This extends the repository's [five-coordinate classification](https://github.com/eliottcassidy2000/math/commit/4853a663d541cf9a14d5759a46bee4e223c15db7), used below as a base case. The distinction from geometric planes over larger fields is substantial: the complex six-coordinate Fermat cubic has [405 projective planes](https://content.algebraicgeometry.nl/2023-2/2023-2-007.pdf), but only the 15 pairings here are rational over \(\mathbb Q\).

## Polarization and the even boundary

The homogeneous condition is \(\sum_i L_i^3=0\). Let \(U\) be the image of the linear map with those rows, and discard any identically zero coordinate. Call the remaining number \(m\). Choose \(u\in U\) with all its coordinates nonzero. By polarization \(B_u(v,w)=\sum_i u_i v_i w_i\) vanishes on \(U\times U\); on the ambient space it is nondegenerate. Thus \(m\ge 2\dim U\).

For \(x\in U\) let \(D_x\) be diagonal with entries \(x_i/u_i\). Polarization says that \(D_x U\subset U^\perp\) for \(B_u\). In the even boundary \(m=2\dim U\), this means \(D_xU\subset U\) for every \(x\). Partition coordinates into classes whose normalized coordinate functionals \(x_i/u_i\) agree on \(U\). A generic \(x\) separates the classes, and the eigenspace projections of \(D_x\) are rational polynomials in \(D_x\). They preserve \(U\), so \(U\) is the sum of its subspaces supported on the separate classes. Each is one-dimensional (the coordinate ratios on it are fixed), and nonzero (project \(u\)). Each class has at least two coordinates by the cubic identity. There is room for exactly two per class, and over \(\mathbb Q\) their ratio must be \(-1\). This also handles the odd-arity case with one inactive coordinate.

The same even argument works for \(\sum c_i x_i^3\) with all \(c_i\in\mathbb Q^\times\): take \(B_u(v,w)=\sum c_i u_i v_i w_i\). An even maximal-rank space exists exactly when one can pair coefficients in the same rational cube class. Each pair's coordinate ratio is forced by its two coefficients. For instance, a lone noncube twist cannot be absorbed into one extra mixed direction at maximum rank.

## At odd full support, the extra coordinate is confined to one small block

Now \(m=2\dim U+1\), all coordinates active. Pick \(e\) outside \(U\) in \(U^\perp\), so \(U^\perp=U\oplus\mathbb Qe\) and \(B_u(e,e)\ne0\) because the radical of \(B_u|_{U^\perp}\) is \(U\). For \(x,y\in U\), let \(\ell(x,y)\) be the coefficient of \(e\) in \(D_xy\). It is symmetric bilinear. Moreover
\[
 B_u(D_xy,D_zw)
 =\sum_i x_iy_iz_iw_i/u_i
 =B_u(e,e)\ell(x,y)\ell(z,w).
\]
The middle expression is completely symmetric, so the two-by-two minors of \(\ell\) vanish. Hence \(\ell\) has rank at most one.

If \(\ell=0\), use the even-boundary eigenspace argument without the final count: there are \(\dim U\) rank-one blocks, each using at least two coordinates. Exactly one uses three, impossible over \(\mathbb Q\) by the exponent-three case of Fermat's last theorem and full activity.

If \(\ell\ne0\), let \(K\subset U\) be its kernel, a hyperplane containing \(u\) because \(D_u\) is the identity. For \(x\in K\), \(D_x\) preserves both \(U\) and \(K\). For the latter, if \(w\in K,\ y\in U\), then \(D_yD_xw=D_xD_yw\in U\), so \(\ell(y,D_xw)=0\). Now form coordinate classes using the normalized coordinate functionals restricted to \(K\). A generic \(x\in K\) splits both \(K\) and \(U\) into their class-supported subspaces. The projection of \(u\) shows every class occurs in \(K\), and its subspace in \(K\) has dimension exactly one. Since \(\dim U=\dim K+1\), exactly one class has dimension two in \(U\); the others have dimension one.

Every block of rank \(a\) needs at least \(2a\) coordinates by the same polarization bound. There is only one coordinate above that total. It either makes a three-coordinate rank-one block, impossible by Fermat, or makes a five-coordinate rank-two block, impossible at full support by the [five-coordinate base case](https://github.com/eliottcassidy2000/math/commit/4853a663d541cf9a14d5759a46bee4e223c15db7). Thus no odd full-support extremizer exists. For \(\dim U=1\) the rank-one-\(\ell\) case cannot occur because \(u\in K\).

## Extension to every odd homogeneous power

The same maximum-rank classification holds over \(\mathbb Q\) for \(\sum_i L_i^d=0\) for every odd \(d\ge3\). Use \(B_u(v,w)=\sum u_i^{d-2}v_iw_i\), which still gives \(D_xU\subset U^\perp\) by polarization. The four-input identity now has middle expression \(\sum_i u_i^{d-4}x_iy_iz_iw_i\), still completely symmetric (and valid at \(d=3\), since \(u_i\ne0\)). All block arguments and size bounds are unchanged. At rank one in three coordinates use Fermat's last theorem for \(d\). At rank two in five, the [parity and pair-hyperplane proof](https://github.com/eliottcassidy2000/math/commit/4853a663d541cf9a14d5759a46bee4e223c15db7) works verbatim except for its mod-two coefficient check: the coefficient of \(x^{d-1}y\) in \((x+y)^d\) is \(d\equiv1\bmod2\), so the \(x+y\) row count is even, and coefficients of \(x^d,y^d\) give the other even counts. On each pair-sum hyperplane the other three \(d\)-th powers sum to zero, so Fermat again forces a zero; the same parity and linear-kernel argument finishes. For even arity and weights, replace rational cube class by rational \(d\)-th-power class.

**Hostile boundary.** Over \(\mathbb R\) an unpaired three-coordinate block is possible via \((L,L,-\sqrt[3]{2}L)\); the rank bound and block reduction survive, but the rational conclusion does not. For the unweighted Pollock model, a pair's surviving polynomial is exactly \(2T(s)+(s+1)x^2\) after writing its affine indices as \(s+x,s-x\). Integrality and positivity are still constraints in that paired parameterization.

**Typed connection.** Polarizing produces a quadratic orthogonal complement; its surplus over the original parameter space is a single coordinate at odd maximum rank. Full symmetry of the next pairing forces that surplus interaction to have rank at most one. The large affine classification then has only two small arithmetic obstructions, not a new Diophantine test in every dimension.
