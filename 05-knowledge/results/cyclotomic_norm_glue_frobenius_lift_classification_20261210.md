# The glued cyclotomic chart has two Frobenius lifts and one divided difference
December 10, 2026. The [opposite-norm chart](https://github.com/eliottcassidy2000/math/commit/fb55249c47f0482534e17df0d8fc299b86974ebf) provides a local test of the [Fibonacci carry-bit idea](https://github.com/eliottcassidy2000/math/commit/d2b3e3c84140a101dc6e30cf9907e7c837d1995d): distinguish Frobenius on the reduced overlap from Frobenius on the entire integral glue.

For an odd prime \(\ell\), let \(O=\mathbb Z_2[t]/(f)\) for the monic real cyclotomic polynomial of \(\theta=\zeta+\zeta^{-1}\). Its reduction is separable and has \(s=(\ell-1)/(2h)\) factors, with \(h\) the order of \(2\) up to sign modulo \(\ell\). Thus \(O\) is a product of \(s\) unramified local rings. Identifying the opposite chart by reflection of the generator, the glued ring is
\[
 A=\mathbb Z_2[t]/(fg)\ \simeq\ O\times_{O/2O}O
       \simeq O[\epsilon]/(\epsilon^2-2\epsilon),
 \qquad \epsilon=(0,2).
\]
Indeed the exact polynomial pullback follows from \((f)\cap(g)=(fg)\) for relatively prime monic polynomials, and the comparison quotient is \(O/2O\) by the resultant theorem. The last display writes \((a,b)\) uniquely as \(a+((b-a)/2)\epsilon\).

The overlap is the reduced ring \(O/2O\), but the **special fibre of the glued ring** is \((O/2O)[\epsilon]/(\epsilon^2)\). Its Frobenius kills \(\epsilon\). The unramified Frobenius \(\sigma\) applied to both normalized charts is an automorphism of \(A\); however it fixes \(\epsilon\), so it is *not* a lift of special-fibre Frobenius.

## Exact classification

There are precisely \(2^s\) unital \(\mathbb Z_2\)-algebra lifts of absolute Frobenius. On each unramified factor \(O_i\), independently choose one of
\[
 F_+(a,b)=(\sigma a,\sigma a),\qquad
 F_-(a,b)=(\sigma b,\sigma b).
\]
Both lift Frobenius: on the diagonal they raise residue values to the second power, and they send \(\epsilon\) to \(0\) or \(2\), respectively, hence to zero in \(A/2A\).

For exhaustiveness, each idempotent of the finite product is fixed by the prescribed reduction; the idempotents lift uniquely, or directly have components 0 and 1 in the two charts, which must agree in each residue field. Hence work with one unramified factor \(O_i\). On the generic fibre \(K_i\times K_i\) each output field projection selects a single source field projection followed by a field automorphism. On the diagonal the two automorphisms must reduce to residue Frobenius, because reduction on \(A\) forces that even after projection to either normalization. Each is therefore the unique unramified Frobenius. If the two projections choose different source charts, the map on \(\epsilon=(0,2)\) is \(\epsilon\) or \(2-\epsilon\), both nonzero modulo \(2A\). This violates the special-fibre target. Thus the two projections must choose the same chart.

It follows that every actual lift loses generic injectivity, and none commutes with swapping the marked charts: the swap exchanges the two choices on every local factor. For \(\ell=5\) or \(7\) there are exactly two lifts, not a canonical invertible lift.

## Keep both lifts and divide their difference before reducing

Writing \(\Delta=\frac12(F_--F_+)\) on each unramified block (with the result viewed on the diagonal) retains exactly the missing coordinate:
\[
 \Delta(a,b)=\sigma((b-a)/2),\qquad \Delta(\epsilon)=1.
\]
It obeys the integral product rule
\[
 \Delta(uv)=F_+(u)\Delta(v)+F_+(v)\Delta(u)+2\Delta(u)\Delta(v),
\]
by expanding the two ring homomorphisms. Modulo 2 this is a Frobenius-twisted derivation. Swapping the two marks negates the divided difference, so its **residue** is invariant under that swap. Equivalently the two ring maps give two \(2\)-derivations \((F_\pm(x)-x^2)/2\) on the glued ring; their difference evaluates to exactly 1 on the orientation defect \(\epsilon\). The automorphism that keeps both charts can also be reconstructed from the coherent pair: it is \(F_+(x)+\epsilon\Delta(x)\).

Thus the reduced chart does not distinguish the two lifts, but comparison before reduction is sufficient, and its residue reads the surviving nilpotent direction. This is an exact toy model for marked transport and a mixed reading; it is not an absolute shtuka or a construction over all primes.
