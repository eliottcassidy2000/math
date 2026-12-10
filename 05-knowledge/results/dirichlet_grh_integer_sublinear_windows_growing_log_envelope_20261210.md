# Dirichlet GRH from integer comparisons in shrinking relative prime windows

The seminar's fixed-band quadratic test controls a prime discrepancy rather than its direction. This allows a different exact criterion: no smoothing, no logarithmic weights, no zero locations, and a prime window whose relative width tends to zero. The test uses the magnitude, so it does not conflict with the conditional sign-change obstruction for raw step windows.

For an integer \(X\ge4\) put \(k(X)=1+\lfloor\log_2 X\rfloor\) (its binary length) and
\[
 h(X)=\left\lfloor\frac{X}{2^{\lfloor\sqrt{k(X)}\rfloor}}\right\rfloor,\qquad
 S_\chi(X)=\sum_{X-h(X)<p\le X}\chi(p).
\]
A primitive nonprincipal real Dirichlet character \(\chi\) has GRH if and only if the following entirely integer comparison holds for every sufficiently large integer \(X\):
\[
 \boxed{\, S_\chi(X)^2\le X\,k(X)^4\, .}
\]
In particular \(h(X)=X\exp[-(\sqrt{\log 2}+o(1))\sqrt{\log X}]\). No fixed multiplicative upper/lower cutoff ratio greater than one is necessary.

## GRH implies the window envelope

The standard GRH estimate for a fixed primitive nonprincipal character is \(\psi(x,\chi)=O_\chi(\sqrt{x}\log^2(2x))\), by the truncated explicit formula and its zero counting estimate. Removing prime powers costs \(O(\sqrt x\log x)\); partial summation yields \(\sum_{p\le x}\chi(p)=O_\chi(\sqrt x\log(2x))\). Taking a difference at the two endpoints of the displayed window gives the same order. The extra logarithm in the allowed magnitude \(\sqrt X\,k(X)^2\) absorbs the constant eventually. No short-interval refinement of the GRH estimate was assumed.

## The key finite gluing is an exact backward partition

Assume the integer comparisons hold. For an integer \(X\), define \(X_0=X\) and \(X_{j+1}=X_j-h(X_j)\) until reaching the threshold below which the tests were not assumed. The tested windows \((X_{j+1},X_j]\) are disjoint and tile the whole range above that threshold *exactly*. A forward sweep with an uncovered final fraction would not give this bound.

For \(Y\) large and \(Y\le Z\le2Y\), the window width \(h(Z)\) is at least \(Y\exp(-C\sqrt{\log Y})\), for a fixed \(C\). Thus at most \(O(\exp(C\sqrt{\log Y}))\) of the \(X_j\)'s lie in \([Y,2Y]\). Each costs at most \(O(\sqrt Y\log^2 Y)\) in the assumed bound. Summing the descending dyadic ranges and absorbing the fixed initial interval gives
\[
 \left|\sum_{p\le X}\chi(p)\right|
   =O_\chi\left(\sqrt X\,\exp(C'\sqrt{\log X})\,\log^2(2X)\right)
   =O_{\chi,\epsilon}(X^{1/2+\epsilon})\quad(\epsilon>0).
\]
Passing from integer to real upper limits is exact by the integer part.

Consequently \(\sum_p\chi(p)p^{-s}\) is holomorphic on \(\Re s>1/2\) by locally uniform partial summation. The prime-power correction \(\sum_p\sum_{m\ge2}\chi(p)^m p^{-ms}/m\) is absolutely locally uniformly convergent there. Their sum \(G(s)\) agrees with \(\log L(s,\chi)\) in \(\Re s>1\). Hence \(e^{G(s)}=L(s,\chi)\) throughout \(\Re s>1/2\) by the identity theorem and \(L\) is zero-free there. The functional equation completes GRH, including the exclusion of an exceptional real zero.

## Complex characters: a literal integer test for an entire orbit

For a primitive nonprincipal character of order \(d\), the same argument gives a single integer test for the GRH of all characters in its Galois orbit. Take
\[
 \operatorname{Tr}_{\mathbb Q(\zeta_d)/\mathbb Q}
 \big(S_\chi(X)\overline{S_\chi(X)}\big)
 \ \le\ Xk(X)^4
\]
eventually. The trace is a nonnegative integer: it is the sum of the squared magnitudes of the conjugate discrepancies. Under the joint GRH each is bounded as above, with a finite orbit, so the same logarithmic slack suffices. Conversely each conjugate term is bounded by the integer trace; the backward argument applies to each. To compute the trace without approximate complex numbers, put the prime values into bins \(c_r\) for \(\chi(p)=\zeta_d^r\), ignore ramified primes, and use \(\sum_{r,s}c_rc_s\,\operatorname{Tr}(\zeta_d^{r-s})\); the traces are Ramanujan sums.

## Include the principal character and RH on the same windows

For the principal slot use the rational discrepancy
\[
 S_0(X)=\#\{p:X-h(X)<p\le X\}-J_X,
 \qquad \left|J_X-\int_{X-h(X)}^X\frac{dt}{\log t}\right|\le1.
\]
One entirely rational construction is the unit-mesh right Riemann sum, approximating each \(1/\log j\) within \(X^{-2}\) using the positive atanh log series and rational interval inversion. Monotonicity bounds the difference of left and right sums by \(1/\log(X-h(X))\), and rounding costs at most \(h(X)X^{-2}\). Thus the approximation error is less than 1 eventually. The principal arithmetic pole requires this subtraction; a raw residue contrast alone cannot see it.

RH gives \(\pi(X)-\operatorname{li}(X)=O(\sqrt X\log X)\) and hence the stated per-window budget for \(S_0\) by a difference. Conversely the same backward partition gives \(\pi(x)-\operatorname{li}(x)=O_\epsilon(x^{1/2+\epsilon})\): the bounded rounding error in each window is absorbed, and the integrals of \(1/\log t\) tile without a gap. Partial summation gives \(\vartheta(x)=x+O_\epsilon(x^{1/2+\epsilon})\); add the prime powers to get the same estimate for \(\psi(x)\). The Mellin integral for \(-\zeta'/\zeta\), after subtracting \(s/(s-1)\), is then holomorphic throughout \(\Re s>1/2\). Thus \(\zeta\) has no zero there, and symmetry gives RH.

For all Dirichlet characters of any one modulus, one may sum the nonprincipal orbit trace energies and \(S_0^2\) into a single rational left side with the same \(Xk(X)^4\) budget. There are finitely many terms; the extra log still absorbs their constants on the joint conjecture, and conversely every term is nonnegative. Imprimitive characters only change finitely many Euler factors or finitely many ramified primes, with no effect on the detection half-plane. Taking every modulus gives a full Dirichlet-GRH family of rational tests whose relative prime windows all shrink.

In fact any prescribed positive integer width \(h(n)=n^{1-o(1)}\) with \(h(n)\le n-1\) works in this argument: its per-dyadic-range cost is \(Y^{o(1)}\). The displayed binary length and integer square root are just one explicit rational-free implementation. No claim is made that the tested comparisons already have the favorable sign, or that substantially smaller power-law windows can be used with the same budget.
