# Singular triangle cells give an exact fractional Newton slope

December 10, 2026. The [half-cell test](triangle_rail_prime_zero_site_slope_tanh_and_singular_cell_test_20261210.md) and [Euler's zero Jordan chains](https://app.slack.com/archives/C0CR5PHT4LR/p1796881081261639) combine to give actual \(p\)-adic eigenvalue valuations at the singular primes, not just chain lengths modulo \(p\).

Let \(p\) be an odd prime with \(B_p=0\). On the fixed cyclic grid of \(p^2\) sites take the matrix \(J\) with coefficients \(m\) represented by the integers \(0,\ldots,p^2-1\), over \(\mathbb Z_p\). Write \(D\) for the reduction of one open-cell Dirichlet matrix, \(b\) for its zero multiplicity and \(s=b+1\). In the zero primary part of \(J\), **exactly \(s(p-1)\) eigenvalues have valuation \(1/s\)**; all its other eigenvalues have valuation strictly greater than \(1/s\) (including the possibility of zero). Thus \(p=7\), where \(b=2\), gives 18 roots of valuation \(1/3\); \(p=23\), where \(b=1\), gives 44 of valuation \(1/2\). The assertions concern the value-grid operator, not how many of those modes an individual tournament rail excites.

## From \(s\) steps to the same tanh character

The cell is cyclic by the nonzero off-diagonals, so its nilpotent part is one block of size \(b\). Normalize its right zero vector \(x\) by \(x_1=1\); then \(x_{p-1}=\eta\), the reflection sign in the half-cell test. A left zero functional is
\[
 \lambda_i=(-1)^i x_i/i\quad(1\le i<p).
\]
Indeed \(D=\operatorname{diag}(i)K\), where \(K\) has diagonal \(i\), superdiagonal \(1\), subdiagonal \(-1\); conjugating \(K\) by the alternating sign gives \(K^{\mathsf T}\). If \(P_0\) is the zero primary projector for \(D\), write \(D^{b-1}P_0=\gamma x\lambda\), with \(\gamma\ne0\) since the unique block has size \(b\). For example, with \(\det(X-D)=X^b Q(X)\), the \((1,1)\) entry of this rank-one matrix is \(\operatorname{adj}(-D)_{11}/Q(0)=-\gamma\), by the leading polar coefficient of the resolvent.

Let \(N\) denote the integral Fitting summand lifting the generalized zero space of the full grid. This summand exists by lifting the coprime zero/stable factors of the characteristic polynomial over \(\mathbb Z_p\). Modulo \(p\), the generalized zero space surjects onto the \(p\) boundary values \(v_u\): stable vectors have zero boundary values, since the boundary rows vanish and the stable matrix is invertible. In the nilpotent part, \(J^b\) kills any zero-boundary initial state. Its action on a general state depends only on the boundary values, with cell amplitude
\[
 (\bar J^b f)|_{\mathrm{cell}\ u}=\gamma x\,(v_u+\eta v_{u+1}).
\]
In fact the right and left boundary input coefficients have \(\lambda\)-pairing \(1,\eta\), respectively (use the first and last rows), and the endpoint update vanishes modulo \(p\). This also proves \(\bar J^{b+1}=0\) on \(N/pN\).

The integral operator \(U=J^s/p\) is therefore defined on \(N\). For its first digit, evaluate the last \(J\) at site \(pu\), divide this last row by \(p\), and insert the preceding amplitudes. The first site in cell \(u\) has coefficient \(1\), the last in cell \(u-1\) coefficient \(\eta\), and the diagonal in the divided row vanishes modulo \(p\). This gives the induced boundary operator
\[
 \bar U_{\partial}v(u)
 =\gamma\eta\,u\,[v(u+1)-v(u-1)].
\]
The cancellation is exactly the one in the nonsingular problem, but it occurs only *after \(s\) steps*. The polynomials \(K_j(u)=[z^j]((1+z)/(1-z))^u\) again diagonalize it, with eigenvalues \(2\gamma\eta j\), \(0\le j<p\). Modulo \(p\) the boundary operator has exactly one zero mode, the constants. For \(p=3,7,23\) the factors \(2\gamma\eta\) are \(1,3,21\), respectively; these are reproduced by the small continuants for \(\det(X-D)\) and its trailing minor.

## From the boundary quotient to exact multiplicity

Let \(N_\times\subset N\) be the integral Fitting summand on which \(U\) is invertible; its complement has \(U\) nilpotent modulo \(p\). Both are \(J\)-invariant. On \(N_\times\), \(J^s=pU\) implies all eigenvalues of \(J\) have valuation \(1/s\). On its complement the eigenvalues of \(U\) have positive valuation or are zero, giving valuation strictly greater than \(1/s\) for \(J\).

Every mod-\(p\) Jordan block of \(J\) on \(N_\times\) has length exactly \(s\). To see this, \(J^sN_\times=pN_\times\) implies \(pN_\times\subset JN_\times\), so the cokernel is killed by \(p\). Its dimension equals the determinant valuation, namely \(\operatorname{rank}(N_\times)/s\). That dimension counts the zero Jordan blocks, and their lengths are all at most \(s\); equality in their average length forces every one to have length \(s\).

The reduction of \(N_\times\) surjects onto the boundary's \(p-1\) nonzero slope modes: boundary restriction intertwines \(U\) and preserves its Fitting decomposition. The map \(v\mapsto(v_u+\eta v_{u+1})_u\) is injective on those modes, as its kernel is either zero or constants. The displayed formula for \(\bar J^b\) therefore gives rank \(p-1\) on the reduction of \(N_\times\). Each block of length \(s=b+1\) contributes exactly one to that rank. This proves the asserted exact number, including at agreeing boundaries where shorter chains exist.

This is a concrete gluing correction rather than a new arithmetic-geometric object: the obstruction to inverting one cell is absorbed by taking its true Jordan-chain length, and the first boundary operator becomes diagonal in the same coordinate system as in the ordinary case.
