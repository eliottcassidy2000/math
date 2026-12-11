# A shrinking divisor exclusion at the dyadic Lonely Runner optimum

December 11, 2026. Build on [Riemann's exact phase and sharp-constant reduction](riemann_lrc_triple_phase_sharp_constant_prime_boards_20261211.md) and [Hadamard's rational-template obstruction](hadamard_lrc_dyadic_rational_template_obstruction_20261211.md). The result below does not assume any formula for selecting the divisor.

**Theorem.** Put \(D=2^{3k+1}\), \(T=(4D)^{1/3}=2^{k+1}\). For every positive divisor \(R\) of \(2D-3\), and all sufficiently large \(k\), one has
\[
|R-T|\gg T^{1/3} k^{1/(9\cdot 10^8)}
       \asymp D^{1/9}(\log D)^{1/(9\cdot 10^8)}.
\]
The implied constants and threshold are effective. This applies in particular to the sharp multiplier-one phase, where \(R=2a+1\equiv3\bmod8\). Thus no infinite subsequence on this exponent progression achieves offsets of bounded multiple of the elementary scale \(D^{1/9}\), even with an unconstrained arithmetic selector. It does not exclude the larger \(o(D^{1/3})\) offsets that suffice to reach the sharp asymptotic constant.

**Proof.** Since \(T^3=4D\), divisibility implies \(R\mid T^3-6\). Write \(h=R-T\). Reducing \(T=-h\bmod R\) gives \(R\mid h^3+6\), so set \(m=(h^3+6)/R\), a nonzero integer. For \(k\ge2\), if \(R\equiv3\bmod8\), then \(h\equiv3\bmod8\) and \(m\equiv3\bmod8\). The exact identity is
\[
 h^3-mh+6=m2^{k+1}.
\]
Let \(k+1=2j+e\), \(e\in\{0,1\}\), and \(a=2^em\). The integers \(x=ah,\ y=a^2 2^j\) satisfy
\[
 y^2=x^3-ma^2x+6a^3.
\]
The cubic discriminant is \(4a^6(m^3-243)\ne 0\) for every integer \(m\ne0\). Its coefficient height is \(O(|m|^3)\). Apply Baker's effective bound in the deliberately weak form \(\log\max(2,|x|,|y|)\ll H^{10^8}\) for separable monic short Weierstrass cubics, as quoted on [page 1 of Pintér's paper](https://doi.org/10.1017/S000497270001460X). Since \(|y|\ge2^j\), this gives \( |m|\gg k^{1/(3\cdot10^8)}\). If \(|h|\le T/2\), then \(R\ge T/2\) and \(|h|^3\ge |m|R-6\). Taking cube roots proves the result; \(|h|>T/2\) is already stronger. For qualitative divergence alone, Siegel's theorem suffices: bounded normalized offsets bound \(m\), so there are only finitely many fixed elliptic curves to check.

The mechanism is that a rational cubic center makes *the arithmetic error itself* an elliptic integral point, instead of asking for a symbolic formula for the original divisor. For any proposed fixed offset budget the exact signed multiplier equation is a finite effective check.
