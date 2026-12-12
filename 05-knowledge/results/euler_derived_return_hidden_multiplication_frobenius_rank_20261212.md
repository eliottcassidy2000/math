# Hidden multiplication in the derived return: exact power ranks

[Hadamard's derived return ranks](https://github.com/eliottcassidy2000/math/commit/190522815be37f7fa86c22efd9e808201b171225) determine the graded dimensions, and inclusion and trace ranks, from minimum slot lengths. They do **not** determine the multiplication on degree-zero homology, even when all such dimensions and ranks are given at every wild level. There is a closed formula for a second reading that detects the difference.

Work on the common tame-fixed sector, over a finite field K of characteristic p. Use spatial periods \(N_i=p^{f_i}\), return scalars \(t^{s_i}\) with \(s_i=p^{v_i}\) (allow \(s_i=\infty\) and \(t^\infty=0\)), and difference-test powers \(k_i=a_iN_i\). These scalars occur for pure p-power twists \((1+t)^{p^{v_i}}-1=t^{s_i}\). In wild coefficient length \(\ell\), put
\[
L=\min_i a_i s_i,\qquad \lambda=\min(\ell,L).
\]
Here a zero test power makes the corresponding coefficient one and kills the complex; assume \(\lambda\ge1\). Then the zero-grade homology algebra is exactly
\[
B=K[t,X_1,\dots,X_r]/(t^\lambda,\ X_i^{N_i}-t^{s_i}).
\]
Indeed the images of \(X_i^{k_i}\) generate the single ideal \(t^L\), and the spatial monomials \(0\le u_i<N_i\) are a free basis before that quotient.

## Exact internal Frobenius-image rank

This is the ring p-power map, not the coefficient return permutation named Frobenius in the normal-basis model. For \(P=p^j\) define \(g_i=\gcd(P,N_i)\) and
\[
d_j=\gcd\bigl(P,\ (P/g_i)s_i:\ s_i\ne\infty\bigr).
\]
Then the semilinear rank of \(z\mapsto z^P\) on \(B\) is
\[
\boxed{\qquad \lceil\lambda/d_j\rceil\prod_i(N_i/g_i).\qquad}
\]
In particular the p-divisibility of the exponent grid that survives the internal power map is an independent reading: \(v_p(d_j)=\min(j,\ \min_i(v_i+\max(0,j-f_i)))\).

**Proof.** For a basis monomial \(t^a X^u\), its power has spatial residue \(w_i=P u_i\bmod N_i\) and coefficient exponent
\[
P a+\sum_i s_i\lfloor P u_i/N_i\rfloor.
\]
Fix an attainable residue tuple; there are \(\prod_i(N_i/g_i)\) of them. The preimage quotients in coordinate i are \(0,P/g_i,\ldots,(g_i-1)P/g_i\), with zero quotient always attainable. For an infinite \(s_i\) use only quotient zero, as the others give the zero monomial. Every surviving exponent is a multiple of \(d_j\). If \(d_j<P\), choose an axis attaining \(d_j=(P/g_i)s_i\) (all these numbers are p-powers) and keep every other quotient zero. This axis alone realizes \(0,d_j,\dots,P-d_j\), since \(g_i\ge P/d_j\). Adding \(P a\) realizes every multiple of \(d_j\) below \(\lambda\). If \(d_j=P\), use zero for all quotients and the same conclusion is immediate. Different residue/exponent monomials are independent; the finite field is perfect so their span is the full image.

## A 2 by 2 comparison that passes all graded rank reads

Take p=2, \(N_1=N_2=2\), \(k_1=4,k_2=8\). Compare twists \((\sigma^2,\sigma)\) and \((\sigma^2,\sigma^2)\) at all coefficient degrees \(2^m\). The valuations are respectively \((2,1)\) and \((2,2)\), and both slot minima equal 4 everywhere. Thus all Koszul dimensions, Jordan sizes, and inclusion/trace ranks in every homology grade agree throughout the tower.

In length \(\ell\ge4\), the two degree-zero homology algebras instead simplify as
\[
B_1\simeq K[y,z]/(y^8,z^2),\qquad
B_2\simeq K[t,u,v]/(t^4,u^2,v^2).
\]
For the first use \(t=y^2,\ z=X_1+t\); for the second use \(u=X_1+t,\ v=X_2+t\). Their internal power ranks at exponents \(1,2,4,8\) are \((16,4,2,1)\) and \((16,2,1,1)\). The first has an element whose fourth power is nonzero although its eighth vanishes; in the second every nilpotent has fourth power zero. No algebra isomorphism can preserve those reads. At \(\ell=2\) the square map already distinguishes them (ranks two and one). Equality of the additive derived transport is therefore not equality of gluing as algebras. This is a finite counterexample and an exact derived-ring diagnostic, not an absolute shtuka.
