# The next digit of the even norm is Bernoulli, not Fermat

Let \(p=2n+1\ge5\) be prime, \(Q=(2^{p-1}-1)/p\), and \(S_n=N_n/(p-2)!=\sum_{j=0}^{n-1}\binom{2j}{j}/(4^j(2j+1))\). Then
\[
 \boxed{S_n\equiv(-1)^{n+1}\left(Q-\frac{p^2}{16}B_{p-3}\right)\pmod{p^3}.}
\]
In particular, the third-digit test is \(Q\equiv p^2 B_{p-3}/16\bmod p^3\), not the bare condition \(Q\equiv0\bmod p^3\). The first two digits are [Sun's Theorem 1.1(i)](https://arxiv.org/pdf/0911.2415), independently recovered by [Gauss's harmonic expansion](https://github.com/eliottcassidy2000/math/blob/f0150fd634a0cba48c3f93ca2499a5d4bdddb51f/05-knowledge/results/slack_seminar_even_edge_norm_adjacent_wieferich_fermat_20261210.md) and Euler's norm calculation. Sun's polynomial comparison supplies the entry point to recover every nonconstant coefficient of the comparison polynomial modulo \(p\).

## One comparison polynomial, evaluated at all squared odd phases

Set \(a_j=\binom{2j}{j}/(4^j(2j+1))\), and define
\[
 F(T)=\sum_{j<n} a_j\prod_{i=1}^{j}\left(1-\frac{T}{(2i-1)^2}\right)\in\mathbb Z_{(p)}[T].
\]
Its degree is at most \(n-1\) and \(F(0)=S_n\). The coefficient recurrence for \(y(z)=\sin(u\arcsin z)/u\) follows from \((1-z^2)y''-zy'+u^2y=0\), with \(y(0)=0,y'(0)=1\). Its \(z^{2j+1}\) coefficient is exactly the summand of \(F(u^2)\). If \(u=2s+1\) is odd positive, the series terminates at \(j=s\). Thus at the \(n\) phases \(0\le s<n\) nothing was truncated:
\[
 F((2s+1)^2)=\frac{(-1)^s}{2s+1}.
\]
At \(u=p\) just one term is missing. That term is \((-1)^n4^n/p\) (evaluate the displayed coefficient product at \(j=n\), or take the leading term of the Chebyshev polynomial). Therefore **exactly** \(F(p^2)=(-1)^{n+1}Q\). These evaluations are the trigonometric identity underlying Sun's comparison. The new step is to use *every* smaller odd phase, not just the adjacent phase \(p\).

The odd residues \(1,3,\ldots,p-2\) represent each pair \(\{\pm t\}\) exactly once. Their squares are the full multiplicative subgroup of order \(n\); character orthogonality on that subgroup extracts each coefficient:
\[
 [T^d]F\equiv\frac1n\sum_{s=0}^{n-1}\frac{(-1)^s}{(2s+1)^{2d+1}}\pmod p,\qquad 0\le d<n.
\]
In particular the apparent finite double sum for the \(p^2\) error is just one cubic Fourier moment on the phase group.

## All nonconstant coefficients

For \(1\le d<n\) put \(r=2d+1\), \(m=p-r\), and \(A=2^{r-1}\) in \(\mathbb F_p\). Let \(H_b^{(r)}=\sum_{k=1}^b k^{-r}\). Reversing \(k=n-s\) and splitting \(k\) into odds and evens gives
\[
 \sum_{s=0}^{n-1}\frac{(-1)^s}{(2s+1)^r}
 =\frac{(-1)^n}{2^r}\left(H_n^{(r)}-2^{1-r}H_{\lfloor p/4\rfloor}^{(r)}\right)
 \quad\text{in }\mathbb F_p.
\]
In the power-sum identity replace \(k^{-r}\) by \(k^{m-1}\). The terminal arguments of \(B_m(x)\) are \(1/2\) and either \(1/4\) or \(3/4\); the latter two agree since \(m\) is even. The duplication identity gives \(B_m(1/2)=(2^{1-m}-1)B_m\) and \(B_m(1/4)=2^{-m}(2^{1-m}-1)B_m\). These are legitimate reductions because all Bernoulli numbers through \(m\le p-3\) are \(p\)-integral, also directly from their defining recurrence. It follows that
\[
 H_n^{(r)}\equiv(2A-2)B_m/m,\qquad
 H_{\lfloor p/4\rfloor}^{(r)}\equiv(A(2A-1)-1)B_m/m.
\]
Subtract with weight \(1/A\). The multiplier simplifies to \(1/A-1\). Since \(1/n\equiv-2\) and \(m\equiv-r\), the entire nonconstant coefficient list is
\[
 \boxed{[T^d] F\equiv (-1)^n\frac{2^{1-r}(2^{1-r}-1)}{r}B_{p-r}\pmod p
 \quad(1\le d<n,\ r=2d+1).}
\]
At \(d=1\) the scalar is \(-1/16\) times \((-1)^n\). Now \(F(0)\equiv F(p^2)-p^2[T]F\bmod p^3\) proves the stated norm law.

## Repeated-prime and boundary interpretation

This is a finite marked comparison: the endpoint substitution \(T=p^2\) kills all nonconstant coefficients at precision \(p^2\); restoring one digit reads exactly the first nonconstant moment. It continues the repo's [Bernoulli boundary work](https://github.com/eliottcassidy2000/math/commit/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7), here with a precise squared-phase Fourier transform. The common mark is compatible with the Fermat-divisor multiplicity at the first two digits, but needs Bernoulli data at the next. For a specified Fermat divisor \(p\), if \(v_p(F_j)\ge4\), then the new formula says \(p^3\mid N_n\) **iff** \(p\mid B_{p-3}\); if \(v_p(F_j)=3\), there is instead a possible cancellation with the leading quotient. Neither statement restricts how many Fermat primes exist.

Direct modular recurrence checks: all 76 primes \(5\le p<400\). The residual digit \((S_n-(-1)^{n+1}Q)/p^2\bmod p\) is \(218\) at \(p=1093\), and \(1281\) at \(p=3511\).
