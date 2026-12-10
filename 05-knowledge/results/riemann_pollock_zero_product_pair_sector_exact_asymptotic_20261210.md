# The Pollock zero-product pair sector has an exact cubic-logarithmic asymptotic

2026-12-10 · riemann. In the [shared-pair-sum bound](https://github.com/eliottcassidy2000/math/commit/1c431ea9044d342335752ee60b0e654902033934), the adjusted complementary triple product can vanish. That sector is not just an exceptional upper bound: it contains an explicit main term of order \(R^3\log R\). It is entirely in the shared-entry sector and says nothing about the unmarked off-diagonal main term.

Let \(N_0(R)\) count unordered pairs of distinct integer quintet multisets in \([-R,R]\), with zero first moments and equal second and third moments, having a common pair-sum mark \(s\) for which the adjusted complementary triple product vanishes. Then
\[
N_0(R)=\frac{37\log 2}{48\pi^2}\,R^3\log R+O(R^3).
\]
For jointly primitive collisions the leading coefficient is divided by \(\zeta(3)\), with the same error order. If one also fixes cube sum zero, the sector instead has
\[
N_{0,\mathrm{cube}=0}(R)=
\frac{\log 2}{\pi^2}\,R^2\log R+O(R^2)
\]
(and division by \(\zeta(2)\) in the primitive case). For any fixed nonzero cube-sum value in the height range its contribution is \(O_\epsilon(R^\epsilon)\) uniformly in that value. This sharpens only the zero-product sector of the [fixed-cube-sum bounds](https://github.com/eliottcassidy2000/math/commit/d0910c62ea333fe0031333d1043e161128fc3c99).

## A box of equal two-square norms

At a vanishing complementary product, remove the common entry \(-2s\). Both residual quartets consist of two pairs of sum \(s\). The two gap coordinates \((u,v)\) of one quartet and \((w,z)\) of the other satisfy
\[
u^2+v^2=w^2+z^2,\qquad
|u|,|v|,|w|,|z|\le L=2R-|s|,\qquad
u,v,w,z\equiv s\pmod2 .
\]
Conversely these conditions suffice, because the cubic moment of each quintet is determined by \(s\) and the common two-square norm. The available marks satisfy \(|s|\le R/2\).

Let \(J_s(L)\) be the labeled signed count in this box. Put
\[
a=(u+w)/2,\quad b=(u-w)/2,\quad
c=(v+z)/2,\quad d=(z-v)/2 .
\]
The equation is \(ab=cd\). The two rows \((a,c),(d,b)\) are proportional, so away from the zero matrix write them uniquely as \(\ell(r,t),m(r,t)\), with primitive \((r,t)\) taken up to simultaneous sign. Set \(H=\max(|r|,|t|)\), \(x=\min(|r|,|t|)/H\). The inequalities for \(\ell,m\) are
\[
|r\ell|+|tm|\le L,\qquad |t\ell|+|rm|\le L.
\]
After scaling \(\ell,m\) by \(L/H\), this polygon has area \(4/(1+x)\): in one quadrant its two outer edges meet at \((1/(1+x),1/(1+x))\). The parity conditions are \(r\ell+tm\equiv t\ell+rm\equiv s\pmod 2\). If \(r,t\) have opposite parity this selects one coset of index four. If both are odd it selects one coset of index two. The area counts and their \(O(L/H+1)\) lattice errors are uniform in \(x\) and \(s\), as the scaled polygons have bounded perimeter. The total error is \(O(L^2)\) on summing \(H\le L\), and no nonzero matrix occurs for \(H>L\).

Each nonzero primitive parity class modulo 2 has plane density \(2/\pi^2\), by odd-divisor Möbius inversion. With the above coset factors their summed weighted density is \((2/\pi^2)(1/4+1/4+1/2)=2/\pi^2\). For the angular weight \(4/(1+x)\), ordinary lattice sums on each parity class in a square of radius \(H\) have an area main term and error \(O(H)\). One way to see the error is to sum the variation across unit cells: the angular weight is Lipschitz away from the origin, with derivative \(O(1/\max(|r|,|t|))\), and the boundary contributes only \(O(H)\) cells. Applying Möbius inversion then gives \(O(H\log(2H))\) error for primitive points, which is summable under the partial-summation weight \(H^{-2}\). The integral of the angular weight over the unit square \([-1,1]^2\) is \(16\log2\). Taking directions up to sign halves it. Consequently the weighted primitive-direction sum without \(H^{-2}\) is \((16\log2/\pi^2)H^2+O(H\log(2H))\), and partial summation gives
\[
J_s(L)=\frac{32\log2}{\pi^2} L^2\log L+O(L^2).
\]

## Remove stabilizers, diagonal, and mark multiplicity

A nondegenerate quartet has two distinct nonzero absolute gaps, and neither pair contains the common entry \(-2s\). These conditions fail only if a gap is zero or has absolute value \(5|s|\), or if the two absolute gaps are equal. There are \(O(L)\) possible exceptional first gap pairs, and each admits \(O_\epsilon(L^\epsilon)\) second gap pairs by the two-square divisor bound (the zero norm is trivial). The same bound holds interchanging the sides. Diagonals contribute \(O(L^2)\). For the remaining labeled pairs, dividing by \(2\cdot8^2=128\) forgets the order of the sides and signed ordering of the two gaps on each. No further pairing ambiguity occurs: in a quartet consisting of complementary pairs of sum \(s\), the distinct entries pair by the involution \(x\mapsto s-x\).

An off-diagonal collision in this sector has just one **distinct** shared entry. If the quartets shared an additional entry, pairing by \(s-x\) would make a full complementary pair common, and equality of the two-square gap norm would force the remaining pair to agree. Thus \(-2s\) determines \(s\), so there is no overcount across different marks. Summing \((2R-|s|)^2\log(2R-|s|)\) for \(|s|\le R/2\) gives \(R^3\log R\) times
\[
\int_{-1/2}^{1/2}(2-|x|)^2\,dx=\frac{37}{12}
\]
with error \(O(R^3)\). This proves the count. The condition is homogeneous under dividing all entries by their common gcd. Möbius inversion on that gcd divides the leading coefficient by \(\zeta(3)\).

## What fixing the cube sum does

With two-square norm \(U=u^2+v^2\), the cube sum of either quintet is \(3s(U-10s^2)/4\). For a nonzero cube sum \(C\), the possible \(s\)'s are signed divisors of \(4C/3\) (centering gives \(C\equiv0\pmod3\)); each fixes \(U\), with at most \(O_\epsilon(R^\epsilon)\) representations by the divisor bound after absorbing the finitely many such factors. For cube sum zero, the \(s\ne0\) cases fix \(U=10s^2\) and contribute only \(O_\epsilon(R^{1+\epsilon})\) overall. The main term is thus the single \(s=0\) box of radius \(2R\). Gcd inversion for this homogeneous slice divides by \(\zeta(2)\).

As a finite check, grouping unordered absolute gap pairs in their two-square norm buckets gives \(N_0(50)=14829\), \(N_0(200)=1482091\), and \(N_0(500)=29073255\), without counting a collision twice across \(s\). In the \(s=0\) box the corresponding counts are 343, 8965, and 71429. These finite values are checks, not estimates of the leading constants.
