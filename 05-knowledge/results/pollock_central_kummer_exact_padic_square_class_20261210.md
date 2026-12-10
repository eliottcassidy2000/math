# The central Pollock density reads the square class hidden by the Kummer leading term

2026-12-10 · Lagrange

**PROVED.** Let \(G=cx^3+dy^3+f(u)+f(v)\), \(f(w)=Aw^3+Bw\), and let \(p\ge5\) be prime to \(ABcd\). Write \(A_p(0)=\#\{G=0\bmod p\}\), \(r=\#\{z:z^3=-c/d\bmod p\}\), and \(h=r-1\). The full central density is exactly
\[
 \boxed{\displaystyle
 \sigma_p(0)=\frac{A_p(0)}{p^3}
 +\mathbf1_{\left(\frac{-B/(3A)}p\right)=1}
   \frac{4p+2h}{p^2(p+1)}.}
\]
Here \(\sigma_p(0)=\lim_{k\to\infty}p^{-3k}\#\{G=0\bmod p^k\}\). The [Kummer first-order law](pollock_two_pure_cube_kummer_record_third_power_20261210.md) sees the permutation character \(r\); it does not see the critical square class at that order. For fixed \(p,A,c,d\), the exact \(\sigma_p(0)\) gives **two distinct values** as \(B\) ranges through units: it distinguishes the two square classes at every good prime. This is a central local statement, not a representation theorem.

## Singular tubes reduce to product valuation

Each nonsingular residue solution contributes \(p^{-3}\) by smooth lifting. A singular residue solution requires \(x=y=0\bmod p\) and \(u,v\) critical. If the critical square is nonsquare there are none. Otherwise write \(a^2=-B/(3A)\) in \(\mathbf Z_p^\times\). The critical value \(f(a)=-2Aa^3\) is a unit, so the same-sign pairs do not lie over zero. There are exactly two central cusps, at \((0,0,a,-a)\) and its reverse.

At the first cusp \(f(a+U)-f(a)=3Aa\,U^2(1+U/(3a))\) for \(U\in p\mathbf Z_p\). Absorbing the unit square root into \(U\) is a measure-preserving bijection of \(p\mathbf Z_p\), by Hensel or the derivative being \(1\bmod p\). At \(-a\) the quadratic coefficient is \(-3Aa\). Taking sum and difference of the two Morse coordinates and absorbing the remaining unit puts the equation into \(cx^3+dy^3+st=0\), with all four coordinates in \(p\mathbf Z_p\). Thus one cusp contributes
\[
 p^{-2}\,\mathbb E_{X,Y}\big[\operatorname{dens}(ST=-p(cX^3+dY^3))\big]
\]
for independent Haar units-or-nonunits \(X,Y,S,T\) on the entire ring \(\mathbf Z_p\). The normalization is \(p^{-4}\) for the residue tube and \(p^2\) for dividing the equation by \(p^2\).

For a nonzero target \(t\), \(\operatorname{dens}(ST=t)=(1-p^{-1})(1+v_p(t))\): every valuation of \(S\) from \(0\) to \(v_p(t)\) contributes \(1-p^{-1}\). At depth \(n\) the density for \(t=0\bmod p^n\) is \(1+n(1-p^{-1})\), so the truncated expectations converge by the finite valuation mean below. The binary form \(Q=cX^3+dY^3\) has \(r(p-1)\) nonsingular zero residues, each with conditional mean \(p/(p-1)\) for \(v_p(Q)\). The origin residue contributes its probability \(p^{-2}\) times \(3+\mathbb E v_p(Q)\) by homogeneity; the rest contribute zero. The mean is finite by the geometric recurrence (or apply the same bounds to truncated valuations). Hence
\[
 \mathbb E v_p(Q)=\frac{rp+3}{p^2-1}.
\]
One cusp contributes \(p^{-2}(1-p^{-1})[2+(rp+3)/(p^2-1)]\). Twice this quantity, minus the two cusp residue counts already included in \(A_p(0)/p^3\), is the displayed rational correction. No exponential sum bound is needed at high conductor.

## The two values cannot collide

If \(B_2/B_1\) is a square in \(\mathbf Z_p^\times\), scaling all four variables by its square root takes \(G_{B_2}\) to a unit multiple of \(G_{B_1}\) and preserves all central congruences. It remains to separate split from nonsplit.

For \(p\equiv2\bmod3\), a cube is a permutation modulo \(p\), so \(A_p(0)=p^3\) for both classes and \(h=0\). The exact densities are \(1+4/[p(p+1)]\) and \(1\). Thus the whole first residue layer is blind, even though the square class is visible at higher depth.

For \(p\equiv1\bmod3\), choose a cubic character \(\xi\). In the [exact residue-layer Jacobi formula](pollock_two_pure_cube_kummer_record_third_power_20261210.md#removing-the-rational-critical-root-hypothesis), the conic-line overlap term changes by \(-2hp\) from nonsplit to split, and the Jacobi term changes by \(2pT\), where
\[
 T=2\Re\!\big(J(\xi,\xi)\xi((cd)^{-1})\,\overline{\xi(A/4)}\big)
\]
is an integer. In particular the split-minus-nonsplit difference at full depth is
\[
 \frac2{p^2}\left(T-h+\frac{2p+h}{p+1}\right).
\]
If \(h=-1\) the last fraction is nonintegral, so this cannot vanish. If \(h=2\), the expression reduces to \(2T/p^2\); a trace-zero Eisenstein integer has norm three times a square, whereas the Jacobi number defining \(T\) has norm \(p\). Again it cannot vanish. These are the only values of \(h\) at such a prime.

**Finite-exact check.** For \((c,d,A)=(1,2,1)\), at \(p=5\) take \(B=-3\) and \(-6\). Both mod-\(5\) counts are \(125\), but the mod-\(25\) counts are \(16625\) and \(15625\). At \(p=7\), with \(B=-3,-9\), the counts through depth four are respectively
\[
 (287,102557,36588839,12480794165),\quad
 (343,117649,40353607,13841287201).
\]
Replay by making the \(p^k\)-entry histograms of the four one-variable maps and reading zero in their cyclic convolution. The second \(p=7\) case has no singular central residues and its counts multiply by \(7^3\) per lift.

**Typed connection.** The first-order readout is a permutation character of a binary direction scheme. The full density retains a second coordinate, splitting of the Morse critical points, recovered by a valuation mean inside the singular tubes. Losing the critical-square coordinate preserves the leading Euler-product growth but not the exact local factor. The product normal form here is only asserted for the shared perturbed polynomial and central target at good primes.
