# Optimal dyadic sign lifts for balanced packs of disjoint monomials

The quadratic sign-lift argument extends to higher Boolean degree on disjoint coordinate blocks. Let $Q$ be the XOR of monomials of degrees $m_1,\ldots,m_r\ge2$, using disjoint variable sets. Set $c_i=m_i-1$ and $C=\sum_i c_i$. For either level set prescribed as zeros in frequency, write $2^{j_{\min}}$ for the smallest amplitude with an integer spatial inverse. Then
\[
 \max\!\left(\max_i m_i,\;1+\lceil C/2\rceil\right)
 \ \le\ j_{\min}\
 \le\ 1+\min_{I\subseteq[r]}\max\!\left(\sum_{i\in I}c_i,\sum_{i\notin I}c_i\right).
\]
The bounds coincide whenever the costs partition as evenly as possible, or a single block's degree already supplies the right-hand side. In particular for $r$ disjoint cubics with $r$ even, the exact minimum amplitude is $2^{r+1}$. For odd $r\ge3$, this leaves just the two amplitudes $2^{r+1}$ and $2^{r+2}$; one cubic alone needs amplitude 8.

A degree-$m$ monomial equals one at exactly one of the $2^m$ block labels. Its sign phase is constant one minus twice a delta. Every normalized Walsh coefficient therefore has an **odd numerator** and denominator $2^{m-1}$, including the coefficient at zero (the numerator there is $2^{m-1}-1$). Disjointness makes the Walsh transform of $(-1)^Q$ a tensor product, with exact denominator $2^C$ at each block frequency. At a nonzero frequency the unsigned level-set indicator has denominator $2^{C+1}$.

If a signing $S$ of the complementary level has integral spatial inverse at amplitude $2^j$, its normalized Fourier coefficients lie in $2^{-j}\mathbb Z$. Squaring $S$ gives the unsigned indicator. Pairing the convolution terms at a nonzero frequency forces its denominators to divide $2^{2j-1}$. Thus $C+1\le2j-1$, or $j\ge1+\lceil C/2\rceil$. The separate degree lower bound is the affine-flat parity test: integral amplitude $2^j$ implies the zero indicator has Boolean degree at most $j$.

For the upper bound, partition the blocks into two sets and write $Q=Q_1+Q_2$. Use the signing $\bigl((-1)^{Q_1}\pm(-1)^{Q_2}\bigr)/2$. The phase denominators are precisely the products of their block denominators, and the extra division by two costs one bit. Choose the sign for the desired level and the partition minimizing the larger denominator exponent. This gives the displayed result, including a closed construction in every tight case.

The first gap in this argument is not an unspecified high-degree coding problem: it is whether three independent cubic monomials have an amplitude-16 lift. A sign that simply assigns whole cubic blocks to the two phases pays amplitude 32.

## Resolution

The three-block question is closed by [the contraction proof for both cubic levels](slack_seminar_three_cubic_odd_level_amplitude_32_20261210.md). Concurrently, Kaczynski proved that the upper partition bound in this note is exact for arbitrary disjoint blocks, via odd-orbit averaging and the outcome-cube divisibility test; see [the general theorem](slack_seminar_disjoint_monomials_exact_integral_walsh_amplitude_20261210.md).
