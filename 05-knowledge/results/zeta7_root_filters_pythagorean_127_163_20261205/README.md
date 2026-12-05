# The 6–8–10 root filters and the unique binary Mersenne norm coincidence

## Three norms on one right triangle

Put \((2b,c,a)=(6,8,10)\). The Pythagorean identity makes a change of discriminant reversible:
\[
N_3(a,b)=a^2+3b^2=c^2+7b^2=N_7(c,b).
\]
Here \(N_D(u,v)=\operatorname{Norm}_{\mathbb Q(\sqrt{-D})}(u+v\sqrt{-D})\). In this case all of
\[
127=100+27=64+63,\quad 163=100+63=127+36,\quad 36+64=100
\]
are linked by the one triangle. In particular \(127\) has two representations with the same imaginary coefficient 3 in two quadratic fields; \(163=N_7(10,3)\). The half-grid labels 27 and 63 are \(3^2\) times the two positive radicands 3 and 7. Independently, \(\zeta(7)\)'s dyadic moment pair has signed weights \(64,-63\), hence sum 1 and difference 127.

**Uniqueness on the binary rail.** Require \(c=2^r\), \(b>0\) odd, and \(a^2=c^2+4b^2\), with \(r\ge2\). Write \((a-2b)(a+2b)=2^{2r}\). Both factors are positive powers of two, say \(2^{r-j},2^{r+j}\) with \(j>0\). As their difference has 2-adic valuation 2, \(r-j=2\). Thus \(r\ge3,\ b=t-1,\ a=2(t+1),\ t=2^{2r-4}\). The transferred norm is \(16t+7(t-1)^2\). Requiring this to equal the dyadic odd response \(2^{2r+1}-1=32t-1\) gives \((t-4)(7t-2)=0\), hence precisely \(r=3,\ b=3,\ a=10\). The next norm pairs are \((1831,2731)\) and \((28807,44683)\), but no further Mersenne match occurs under the stated assumptions. No claim about unrestricted norm representations or Mersenne primality follows.

## Every integer root works if all unwanted evaluations are removed

Use the once-subtracted weight \(w_1\) from the [square-root result](https://github.com/eliottcassidy2000/math/commit/2b7819c401300706e38cc204ce0979359b29db27). We have \(t^6/240\le w_1(x)\le t^6/(240x^3)\), \(t=1-x\). Let \(d\) be any positive integer and put \(x=y^d\). A monomial moment of \(y^j\) for the unsubtracted measure is \(\zeta(7,1+j/d)\); the subtraction adds a rational beta moment. Shifting each argument by an integer leaves \(d\) possible Hurwitz values, represented by \(a=1/d,\ldots,d/d\).

Let \(S_d(y)=(1+y+\cdots+y^{d-1})/d\). Force \(P=S_d Q\) with \(Q(1)=1\). All nontrivial \(d\)-th roots of unity are exact zeros of \(P^2\), so the sums of its coefficients in the \(d\) residue classes are all equal to \(1/d\) by finite Fourier inversion. Summing the \(d\) Hurwitz values gives \(d^7\zeta(7)\), simply by partition into residue classes (see [DLMF §25.11](https://dlmf.nist.gov/25.11)). Thus the only irrational term in the square moment is exactly \(d^6\zeta(7)\). More generally for \(P=S_d Q\) with unrestricted \(Q\), it is \(d^6 Q(1)^2\zeta(7)\). The rational Gram subblock on \(Q(1)=0\) gives a rational approximant by the same Schur complement as before.

The polynomial problem has normalized weight \(d y^{d-1}S_d(y)^2w_1(y^d)/d^6\). It is squeezed between
\[
\frac{d}{240}(1-y)^6y^{5(d-1)}
\quad\text{and}\quad
\frac{d}{240}(1-y)^6y^{-2d-1},
\]
since the middle shape without the log correction is \((d/240)(1-y)^6 y^{d-1}S_d^8\) and \(y^{(d-1)/2}\le S_d\le1\). As \(\deg P<h\) means \(\deg Q\le h-d\), apply the shifted Jacobi lower kernel at degree \(h-d\) and \(\beta=5(d-1)\). For the upper comparison use \(Q=y^{d+1}R\), degree of \(R\) at most \(h-2d-1\), with \(\beta=1\). For fixed \(d\) the two bounds prove an exact leading term
\[
E_{h,d}=15120\,d\,h^{-14}(1+O_d(h^{-1})).
\]
The multiplier filters themselves compose by \(S_{ab}(y)=S_a(y)S_b(y^a)\). This is a genuine recursion for isolation, not a decimal approximation to roots. The integer-root coefficient triple at \(d=6,8,10\) is \((90720,120960,151200)\), a right triangle of constants. The middle coefficient equals \(\sigma(30240)\), since \(\sigma(30240)=4\cdot30240\) and \(C_8=4C_2\). The divisor-sum fact is separate from the analytic derivation. Larger \(d\) costs polynomial degrees and shifts rational denominators; none of these identities close the irrationality gap.
