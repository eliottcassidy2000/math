# The discriminant −23 cubic: every smooth Type I packet cancels at the lattice scale

December 10, 2026. The [overnight nonabelian handoff](grh_overnight_deficit_only_nonabelian_handoff_20261209.md) identifies \(K=\mathbb Q(\alpha)\), \(\alpha^3-\alpha-1=0\). Here the nonabelian standard character has an unconditional smooth Type I estimate, uniformly over rational residue classes and including the ramified prime in the modulus. The remaining genuinely bilinear part is not estimated; no new RH is claimed.

Write \(L(s)=\zeta_K(s)/\zeta(s)=\sum a(n)n^{-s}\), and let \(w\) be smooth with compact support in \((0,\infty)\). For \(Q\le\sqrt X\) and any \(c\bmod Q\),
\[
 \sum_{n\equiv c\bmod Q}a(n)w(n/X)
 \ll_{w,A}\frac{X\tau(Q)}Q\left(\frac{Q}{\sqrt X}\right)^A
 \quad\text{for every } A>0 .
\]
In particular any fixed power gap below \(\sqrt X\) gives arbitrary power savings, even on nonunit residues.

## Matched norm packets

With \(q_0(x,y)=x^2+xy+6y^2\), \(q_1(x,y)=2x^2+xy+3y^2\), the coefficients are \(a(n)=(r_{q_0}(n)-r_{q_1}(n))/2\). The splitting field is the Hilbert class field of \(\mathbb Q(\sqrt{-23})\), and the three reduced quadratic forms lie in the principal and two inverse ideal classes. The two inverse forms have the same theta series. This is the standard dihedral theta description, as in [Serre](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf#page=13) and [Zagier](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=42).

The two forms have exactly the same solution count in every residue at every modulus. One argument valid even at 23 is to write the second form as a norm on an ideal \(I\) divided by its ideal norm. Locally \(I\) has a generator \(\alpha\), giving the usual norm form times the rational unit \(u=N(\alpha)/N(I)\). Since the class of \(I\) has order dividing 3, \(I^3=(\beta)\) and \(u^3=N(\alpha^3/\beta)\) is a unit norm. The unit norm quotient has exponent dividing 2 (scalars give squares), so \(u\) is a unit norm too. Multiplication by a suitable local unit identifies the forms integrally. No positivity or cancellation over primes is involved.

The number of solutions of the local norm congruence modulo \(\ell^j\) is at most \((j+1)\ell^j\). At a split prime the form is equivalent to \(xy\): partition the first coordinate by valuation and count partners, each tier contributing at most \(\ell^j\). At an inert prime a nonzero target of valuation \(v<j\) forces \(v\) even; strip \(\ell^{v/2}\) from both coordinates and use the norm on units of the unramified quadratic extension, whose fiber has size \((1+\ell^{-1})\ell^{j-v}\) at modulus \(\ell^{j-v}\). Restore the \(\ell^v\) lifts; the zero target contributes at most \(\ell^j\). At 23 complete the square to \(x^2+23y^2\). The two summands have different valuation parity. For even \(v<j\) scale both coordinates by \(23^{v/2}\); for odd \(v=2r+1\) scale \(x\) by \(23^{r+1}\), \(y\) by \(23^r\), and divide by \(23^v\). The unit-target congruence then has at most two roots in the unit coordinate for each value of the other, and the restoring lifts yield at most \(2\cdot23^j\). At zero, the two required coordinate depths sum to \(j\). CRT therefore bounds the number of contributing lattice cosets by \(Q\tau(Q)\), uniformly in the target.

Apply Poisson separately to every lattice coset modulo \(Q\). A form contributes a zero dual mode equal to \(X/Q^2\) times the fixed smooth integral, which depends on its determinant and is equal for the two forms. Exact equality of coset counts cancels this mode. Each nonzero dual mode is bounded by rapid Fourier decay on the covector scale \(\sqrt X/Q\). Summing them and the \(Q\tau(Q)\) cosets gives the estimate.

## Exact logarithmic-derivative split

Let \(b(n)\) be the Dirichlet inverse of \(a(n)\), \(\Lambda_L\) the coefficients of \(-L'/L\), and use subscripts for value cutoffs. One has
\[
 \Lambda_L
  = \Lambda_{L,\le V}
    +b_{\le U}*(a\log) - b_{\le U}*a*\Lambda_{L,\le V}
    +b_{>U}*(a*\Lambda_{L,>V}).
\]
This follows from \(a*\Lambda_L=a\log\) and \(b*a=\mathbf1_{\{1\}}\). In a smooth interval \(n\asymp X\) with \(V\ll X\), the first term is absent. For the middle two terms, fix the short convolution factors, whose product is \(\le UV\). In a progression \(n\equiv c\bmod Q\), the remaining variable either has no allowable class or one class mod \(Q/\gcd(Q,d)\) where \(d\) is the fixed product. Its lattice scale is \(\sqrt{X/d}\). Thus if \(UVQ^2\le X^{1-\epsilon}\), both middle terms contribute \(O_{w,\epsilon,B}(X^{-B})\) for any fixed \(B\), uniformly in \(c\). Here \(a\log\) amounts to the same smooth test times \(\log(X/d)\) plus a fixed logarithm on its compact support; the short coefficients have at most polynomial total mass by the finite-degree Euler factors. The last term retains two genuinely long coupled factors. Prime powers in \(\Lambda_L\) can be removed at the usual square-root scale, but doing so does not bound this long-long term.

The local form equality and its two-dimensional Poisson cancellation are arithmetic inputs not supplied by an arbitrary nonnegative Fourier packet. The exact remaining obstacle is a Type II estimate, not a loss of one more elementary prime-square correction.

Exact finite checks compared every target residue for moduli 2, 4, 8, 9, 23, 46, 49, 529 and 625. In particular the two forms have identical local count vectors at 23², where the maximum fiber count is 1058.

## Unit packets extend past the square-root lattice scale

For odd \(Q\) coprime to 23 and \((c,Q)=1\), one can also exploit cancellation inside each nonzero Poisson frequency:
\[
 \sum_{n\equiv c\bmod Q}a(n)w(n/X)
 \ll_{w,A}\tau(Q)\sqrt Q
 \begin{cases}
 (Q/\sqrt X)^A,&Q\le\sqrt X,\\
 1,&Q\ge\sqrt X .
 \end{cases}
\]
In the large-modulus range this saves against the natural packet size \(X/Q\) all the way to \(X^{2/3-\epsilon}\), without assuming prime cancellation.

For either quadratic form and dual frequency \(\xi\), the Fourier transform of a mod-\(Q\) norm slice is an elementary Kloosterman combination. Insert \(Q^{-1}\sum_s e_Q(s(q_i(x)-c))\), and write \(g=(s,Q)\). The quadratic sum vanishes unless \(g\mid\xi_1,\xi_2\); then it gives \(g^2\) identical lifts times the nonsingular binary quadratic Gauss sum mod \(Q/g\). Since \(Q/g\) is odd and the determinant is prime to it, completing the square gives a Gauss factor of modulus \(Q/g\), independent of the unit part of \(s\) (two quadratic factors make its character even), times an inverse-frequency phase. Summing \(s/g\) gives a Kloosterman sum mod \(Q/g\) whose first entry is \(-c\), a unit. The residue \(s=0\) is included by taking \(g=Q\) and modulus one. The [Weil bound, Iwaniec–Kowalski Theorem 11.11](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=14) therefore yields the uniform bound
\[
 |\widehat{1_{q_i=c}}(\xi)|\le \tau(Q)\sqrt Q
       \sum_{g\mid(Q,\xi_1,\xi_2)}\sqrt g .
\]
The zero Poisson mode still cancels identically between the two forms. For each \(g\mid Q\) put \(\xi=g v\ne0\) in the remaining sum; the smooth integral is bounded by \(O_A(XQ^{-2}(1+g\sqrt X|v|/Q)^{-A})\). If \(Q\ge\sqrt X\), the two-dimensional nonzero lattice sum is \(\ll (Q/(g\sqrt X))^2\), and \(\sum_g g^{-3/2}\) converges. If \(Q\le\sqrt X\), it is \(\ll_A (Q/(g\sqrt X))^{A+2}\); sum again and simplify. This proves the displayed bound for composite \(Q\) as well as primes.

In the exact logarithmic-derivative split, the Type I terms with short product \(d\le UV\) now cost at most \(O_\epsilon(X^\epsilon UV\sqrt Q)\) on a unit residue, because terms with \((d,Q)>1\) do not hit the packet and the new estimate applies to the remaining variable. Hence Type I is power-saving relative to \(X/Q\) whenever \(UVQ^{3/2}\le X^{1-\delta}\). This is genuinely beyond the earlier \(UVQ^2\) range for the nonramified unit packet. It does not shrink the required Type II class of bilinear convolutions to zero.
