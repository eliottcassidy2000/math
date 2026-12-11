# Reciprocal-square completion makes the Pollock cutoff a phase obstruction

2026-12-11. Extend [Hadamard's primitive norm sieve](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md) for the [negative-center bank](cauchy_pollock_negative_center_roth_lift_20261211.md). All conclusions retain the same marked common-center branch. There is both a stronger count and an independent upper bound:

1. In the primitive radius box, write \(H^2=qY\) and assume \(q\) is coprime to 6 (as in the bank). The same main term as Hadamard holds, now with error
\[
 O_{M,\eta}\bigl((Hq)^\eta[Y^{2/3}+q^{1/2}Y^{1/3}+Y^{1/2}]\bigr).
\]
Thus the radius count itself works even at \(q\asymp Y^{2/3}\) and, in this box model, all the way to \(q\le Y^{4/3-\delta}\) with any fixed \(\delta>0\) (and \(Y\to\infty\)).
2. The **particular** negative-center phase requiring the same positive inverse root \(pt\equiv1\) at every odd prime factor of \(r\), and \(p/r-\sqrt[3]5\asymp r^{-2}\), cannot exceed \(q=Y^{2/3+o(1)}\) on a logarithmic scale. A larger-power deficit requires changing that phase or the real approximation branch, not a sharper radius count.

The second statement does not assure existence at a fixed exact constant of the endpoint, and neither result covers the full Pollock bank.

## Switch the large divisor with the short residual norm

Use the same Möbius inversion as Hadamard for divisors \(d\le S\). For the reference main term \(R_q(C)L_xL_z/(M^2q^2)\) times the primitive Euler product, its error and the error from truncation are bounded by
\[
 (Hq)^\eta\bigl(q^{1/2}S+Hq^{-1/2}+Y/S\bigr)
\]
after absorbing logarithms and the smaller rectangle-rounding terms. To bound the omitted contributions, for \(d\asymp D>S\) write \(x=d u,\ z=d v\), and \(n=u^2+v^2\). Then \(1\le n\ll H^2/D^2\), \((d,q)=1\), and
\[
 n\equiv C d^{-2}\pmod q.
\]
Discard the auxiliary modulus and use the divisor bound \(r_2(n)\ll_\eta (Hq)^\eta\) on the number of reduced pairs. The tail is consequently dominated by a **rectangular count on the reciprocal-square graph**, rather than by counting arbitrary multiples of \(d\) before imposing its norm.

For intervals of lengths \(D,N\), this graph has count
\[
 \frac{\varphi(q)}{q^2}DN
 +O_\eta\!\left(q^{1/2+\eta}(1+(D+N)/q)\right).
\]
Here is a complete estimate for the Fourier input. At a primitive local frequency the sum is \(\sum_{u\bmod p^k}^{*} e_{p^k}(a u+b C u^{-2})\). At \(k=1\), the finite-field rational-function [Weil bound, as proved by Cochrane–Pinner using Stepanov](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf) gives \(O(\sqrt p)\): a unit coefficient gives a pole of degree 1 or 2, not divisible by \(p\ge5\). For \(k=2v\), split \(u=y+p^v z\) with \(y\) mod \(p^v\); the inner \(z\)-sum vanishes unless \(a-2bC y^{-3}\equiv0\bmod p^v\). At primitive frequency this has no roots unless both coefficients are units, and in that case at most three roots since \(6bC y^{-4}\) is a unit. Each contributes at most \(p^v\). For \(k=2v+1\ge3\), split first at \(p^{v+1}\), leaving the same critical-root test mod \(p^v\). The lifts \(y+p^v z\) for \(z\bmod p\) contribute a nondegenerate quadratic Gauss sum of magnitude \(\sqrt p\), by the unit second derivative, multiplied by \(p^v\). These give \(O(p^{k/2})\) with an absolute constant at every primitive frequency. If both coefficients are divisible by \(p^d\), pass to conductor \(p^{k-d}\) and gain at most \(p^d\) from the lifts (the all-zero mode also obeys \(p^k\)). CRT then gives \(O_\eta(q^{1/2+\eta}\sqrt{(a,b,q)})\). Summing this against the two interval transforms, group by common \(d\mid(a,b,q)\); each nonzero axis has normalized Fourier \(\ell^1\) sum \(O(\log(2q)/d)\) on those multiples, and the zero axis has coefficient its length divided by \(q\). This proves the box estimate, including intervals longer than \(q\).

Insert \(N\ll H^2/D^2\) and sum dyadic \(D\) from \(S\) to \(H\). The tail for all omitted Möbius terms, counting all eligible divisors rather than merely actual gcds, is
\[
 O_\eta\left((Hq)^\eta
 [Y/S+q^{1/2}+Hq^{-1/2}+H^2q^{-1/2}S^{-2}]\right).
\]
Take \(S\asymp Y^{1/3}\). The last term is \(q^{1/2}Y^{1/3}\), the first is \(Y^{2/3}\), and \(H/\sqrt q=\sqrt Y\). This proves the improved primitive estimate with the same auxiliary residue and main term.

## A Roth ceiling on the specified inverse-root phase

Use Cauchy's integers \(q=(5r-p)t\) and \(D_{\mathrm{bank}}=(t^2(p^3-5r^3)+5r-p)/(3r)\), with \(p/r-\gamma\asymp r^{-2}\), \(\gamma=\sqrt[3]5\). Then \(p^3-5r^3\asymp r\), so \(D_{\mathrm{bank}}\asymp t^2+1\); height \(D_{\mathrm{bank}}\asymp Y^{2/3}\) means \(t\asymp Y^{1/3}\). The prescribed phase is \(pt\equiv1\bmod r_{\mathrm{odd}}\), and \(v_2(r)=3\), hence \(s=8(pt-1)/r\) is integral. If \(r\ge t\), then
\[
 \left|\gamma-\frac{s}{8t}\right|
 \le \left|\gamma-\frac p r\right|+\frac{1}{rt}
 \ll\frac1{rt}.
\]
Roth's lower bound for this irrational algebraic \(\gamma\), applied after reducing the rational (whose denominator is at most \(8t\)), gives \(r\ll_\epsilon t^{1+\epsilon}\). If \(r<t\) the same bound is immediate. Finally \(q\asymp rt\), proving the asserted power ceiling. The constant is ineffective through Roth, as in the original chart. Allowing independent inverse-root signs across prime factors does not give the same linear divisibility; that is a genuinely different candidate phase.
