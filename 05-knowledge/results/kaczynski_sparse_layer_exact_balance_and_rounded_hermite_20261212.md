# Sparse complete-layer gluing: balanced optima and a rounded Hermite law

Continue the complete-layer seam and the fixed-activation two-layer result; compare Euler's [half-density staircase](euler_complete_layer_parity_below_half_hermite_staircase_20261212.md). Fix a number r of nonempty layers, widths w_i summing to n, and k chosen ports, with k>=r and k=r mod 2. A visible seam requires odd occupancy in every layer. The number of visible k-sets is
\[
F_k(w)=[z^k]\prod_i P_{w_i}(z),\qquad
P_u(z)=((1+z)^u-(1-z)^u)/2.
\]

**Sparse theorem.** For every fixed r>=3 and fixed admissible k, for all sufficiently large n the unique unordered maximizing width list has all widths differing by at most one. This is the other direction from the small-layer-plus-reservoir regime: even when k>r and the two-layer optimum is asymmetric, adding a third macroscopic layer eventually eliminates that asymmetry.

## Limit geometry and positive integer transfers

Uniformly on the width simplex, n^-k F_k(w) differs by O_{k,r}(1/n) from
\[
L_k(x)=[z^k]\prod_i\sinh(x_i z), \qquad x=w/n.
\]
This follows term by term from the expansion of the fixed-degree binomial coefficients. The boundary has L=0 and uniform widths give positive L. At any interior point, if u>v are two coordinates, replacing both by (u+v)/2 strictly increases L: the pair factor is (cosh((u+v)z)-cosh((u-v)z))/2, and the coefficient gained at degree 2 multiplies a strictly positive coefficient of degree k-2 from the other r-2 factors. Here r>=3 and k-2>=r-2 of matching parity, so that coefficient is positive. Compactness now places every maximizer at w_i/n->1/r.

The continuum argument alone does not make the integer optimum exact. The adjacent transfer a,b -> a-1,b+1, with d=a-b>=2, has the exact identity
\[
P_{a-1}P_{b+1}-P_aP_b=z(1-z^2)^b P_{d-1}(z).
\]
It follows by expanding the two cross terms of the odd projections. Multiply by H(z), the product of the other r-2 odd factors. The j=0 contribution of (1-z^2)^b is at least (d-1)[z^{k-2}]H, bounded below by c_{r,k}(d-1)n^{k-2} whenever all other widths are at least n/(2r). Every j>=1 contributes in absolute value at most C_{r,k}(d-1)n^{k-2-j}: use binom(b,j)<=n^j and each nonzero coefficient of P_{d-1} of degree l>=1 bounded by (d-1)n^{l-1}, then take a fixed-degree coefficient of H. Thus transferring one unit from a larger to a smaller width strictly improves any maximizing list with a gap of two or more. This proves exact eventual balance, not just limiting balance.

This proof does not assert balance at moderately sized n. For example n=40, r=3, k=7 has the unique maximizer (10,10,20). Exact integer enumeration over n=4..40, r=2..min(n,6), k=r,r+2,..,min(12,n) used 137,167 list/sample comparisons. Independently the transfer identity was checked directly against two-layer binomial sums for 3,820 (a,b,k) with a<=30, 1<=b<=a-2, even k<=min(20,a+b).

## Two layers: the exact real rounding center and its first correction

For fixed even k>=4, put m=k-1, N=n-1, and let alpha be the largest zero of the probabilists' Hermite polynomial He_m. Define
\[
K_j(N,h)=[z^j](1+z)^{(N+h)/2}(1-z)^{(N-h)/2},
\]
viewed as a polynomial in real h. Let h_N be the largest real zero of K_m(N,h). Then for all sufficiently large n the optimal absolute gap d=|a-b| is the nearest integer to h_N of parity n; a midpoint gives both choices. In particular
\[
h_N=\alpha\sqrt{N}-
 \frac{\alpha(\alpha^2+2m-5)}{12\sqrt N}
 +O_k(N^{-3/2}).
\]
The exact rounding statement uses h_N, not a truncated expansion near a midpoint.

Indeed, F_k(a,b)=(binom(n,k)-K_k(n,d))/2, and the transfer difference towards smaller d is exactly K_m(N,d-1). Each fixed-degree rescaled Krawtchouk polynomial j!n^{-j/2}K_j(n,x sqrt(n)) converges coefficientwise to He_j(x), so the normalized objective for minimizing K_k is uniformly coercive (leading coefficient 1, other coefficients bounded). Its minimizing gap divided by sqrt(n) tends to alpha. For completeness, among nonnegative critical points of He_k the outermost is its unique global minimum. The Hermite differential equation gives
\[
\frac{d}{dx}(\mathrm{He}_k^2+(\mathrm{He}'_k)^2/k)
 = 2x(\mathrm{He}'_k)^2/k.
\]
Thus magnitudes at successive critical points strictly increase, and the rightmost critical value is negative by interlacing. Coefficient convergence and simple roots also give exactly one root of K_m(N,d-1) near alpha sqrt(n). Its sign there changes from negative to positive, yielding the nearest-parity rule from adjacent transfers. k=2 instead has the ordinary balanced optimum by maximizing ab.

For the correction expand after setting h=x sqrt(N), z=t/sqrt(N):
\[
(1+z)^{(N+h)/2}(1-z)^{(N-h)/2}
=e^{xt-t^2/2}\bigl(1+(xt^3/3-t^4/4)/N+O(N^{-2})\bigr).
\]
This is uniform on bounded complex t-disks and x-intervals. At x=alpha the coefficient of 1/N after multiplying by m! and dividing by He'_m(alpha) is alpha(alpha^2+2m-5)/12, by the three-term Hermite recurrence; for m=3 the fourth-degree contribution is zero. Simple-root displacement gives the displayed formula. For k=4 the exact center is sqrt(3n-4), as expected.

## Marked matrix cross-cuts: optimal one-erasure repair

Shannon's [opposite-observer construction](shannon_opposite_observer_exact_one_bit_cross_cut_20261212.md) reads each binary comparison along an edge of the rook graph on an m-by-l bank, leaving a common complement bit. For m,l>=2, **exactly ml such reads suffice and are necessary to recover the entire quotient after any one erased read**.

Indeed arbitrary erasure means the chosen comparison graph must be connected and bridgeless, hence every vertex has degree >=2 (count multiedges if queries are repeated). A Hamiltonian cycle in the rook graph attains the bound. If l=2, go down the first column, cross at the bottom, and return up the other column. If l>=3, begin with identical Hamiltonian cycles inside the row cliques. Splice successive rows by deleting the same column-pair edge in the two cycles and inserting the cross-row edges at those columns. Alternate two distinct column-pair edges in the splice sequence, so the needed edge always survives in the most recently joined row. The single relation on the reads is their cycle XOR, furnishing a usable check bit rather than a second observer or a different matrix representation. An independently known anchor bit still resolves the global complement, as in Shannon's theorem.
