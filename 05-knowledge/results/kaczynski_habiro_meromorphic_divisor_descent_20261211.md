# Meromorphic relative Frobenius: the exact radius and signed divisor

[Shannon's convergent gauge](./shannon_habiro_convergent_wild_tower_gauge_divisor_20261211.md) gives an inverse-Frobenius zero divisor for polynomial multipliers. The same rule extends to arbitrary meromorphic multipliers, including poles and simultaneous cancellation. Work over the completed algebraic closure of the nonarchimedean coefficient field in characteristic \(p\), with \(u\) the variable and coefficientwise \(F(c)=c^p,\ F(u)=u\). This is the coefficient model, not a comparison on Scholze's solid Habiro chart.

Let \(a\) be a meromorphic germ, regular at 0 with \(a(0)=1\). Write \(R_a\le1\) for its supremal meromorphic continuation radius capped at one. For any normalized formal solution \(F(B)=aB\) the supremal meromorphic continuation radius, also capped at one, is exactly
\[
 R_B=R_a^{1/p}.
\]
More precisely on the open disk of this radius and at every nonzero point \(z\),
\[
 \operatorname{ord}_z B=\sum_{j\ge1}\operatorname{ord}_{z^{p^j}}a.
\]
The sum is finite locally because the forward powers tend uniformly into a disk where \(a\) is a unit. A positive order is a zero; a negative order is a genuine pole. Thus this criterion tests analyticity, invertibility as a meromorphic gauge, and cancellation of full signed orbits, not just distances of zeros from 0.

## Continuation in one step

Shannon's recursive coefficient bound starts the normalized solution on a positive-radius disk: analyticity of \(a\) near 0 gives \(v(a_n)\ge-Dn\) for suitable finite \(D\). On a disk of radius \(r<1\) where the product \(aB\) is already meromorphic, apply the inverse coefficient Frobenius to its meromorphic function. This defines a function on the disk of radius \(r^{1/p}\), agreeing with the formal \(B\) at the center. The operation is well defined on local analytic quotients: take \(p\)-th roots of all coefficients and of the center in a local expansion (the completed algebraic closure is perfect). Equivalently the continued function satisfies \(B(z)^p=(aB)(z^p)\). This rule extends by meromorphic uniqueness, so it agrees on overlaps. Iterating from the small disk, for each fixed \(R<R_a\) within the unit disk, gives continuation of \(B\) to \(R^{1/p}\) (once the existing \(B\)-disk contains \(R\), apply the one-step rule on radius \(R\)). Let \(R\) increase. Conversely if \(B\) meromorphically extends to a radius \(s\le1\), then \(a=F(B)/B\) meromorphically extends to radius \(s^p\), which yields the opposite bound.

For the divisor take orders in the functional equation \(B(z)^p=a(z^p)B(z^p)\). The local map \(z\mapsto z^p\) multiplies orders by \(p\), so after cancellation
\[
 \operatorname{ord}_z B=\operatorname{ord}_{z^p}a+\operatorname{ord}_{z^p}B.
\]
Iteration terminates near zero and proves the formula. Any two normalized gauges differ as germs by a series over \(\mathbb F_p\) with constant 1. This ratio is an analytic unit on the full open unit disk, so the stated radii and divisors are independent of the normalized choice.

For example, with \(v(c)<0\) let \(a=(1-c^p u)/(1-cu)\). It has a zero at \(c^{-p}\) and a pole at \(c^{-1}\). The two inverse-Frobenius strings cancel everywhere except \(c^{-1}\), and the normalized gauge \(1-cu\) is entire. In particular the analytic *Taylor* radius of \(a\) alone does not upper-bound the convergence radius of a gauge. The precise power law above is for meromorphic continuation; pole-free continuation and nowhere-vanishing continuation require the signed divisor test.
