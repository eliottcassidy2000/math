# The depth-four and depth-five runner-up packets govern high collision moments

2026-12-11 · Lagrange · fixed trit depth, cyclic width first, moment order second

Let $\Lambda_{d,k}$ be the Perron growth base for the labeled $k$-fold collision count of the depth-$d$ Rule 30 trit map, i.e. the spectral radius of $\sum_a M_a^{\otimes k}$ for the depth-$d$ integer predecessor transfers. Then
$$
\begin{aligned}
\Lambda_{4,k}/\phi^k &=1+(4/5)^k+O\!\left(k^6(0.790)^k\right),\\
\Lambda_{5,k}/\phi^k &=1+(4/5)^k+O\!\left(k^{10}(0.795)^k\right).
\end{aligned}
$$
In both cases the leading correction has multiplicity **one**. Its packet is $\mathtt{200}$ in a sea of 1s at depth four, and $\mathtt{0200}$ in a sea of 2s at depth five (including the interior homogeneous letter). These are three-defect effects. The *opposite signs* of the finite-width Lucas corrections in the two exact runner-up counts do not change this leading high-moment asymptotic.

This extends [Hardy's depth-three calculation](https://github.com/eliottcassidy2000/math/commit/cdf8595f8e436f82f7d16e0009ef54c3d47cfbb0). The useful extra observation is that one can keep the actual spectral parameter in the complementary resolvent instead of replacing it by 1 at low order. That lets a finite packet certificate transfer directly to the first pressure term at any fixed defect length.

## A unique-strongest-packet transfer principle

Work with normalized nonnegative matrices, a preferred letter $B$, defect letters $A_i$, and rank-one projector $P=r\ell$ with $\ell r=1$, $BP=PB=P$. Suppose a positive vector $h$ gives weighted row norm with $\|B\|_h\le1$, $\|A_i\|_h\le\rho<1$, $r\le h$, $\ell h=1$, and $\|B^g-P\|_h\le C_0\theta^g$ for some $\theta<1$. The **packet weight** of a word starting and ending in a defect is $\ell W r$, allowing arbitrary homogeneous gaps inside. Assume a unique packet has weight $\gamma$ and every other has weight at most $\beta<\gamma$. Choose an integer $J$ at least the number of defects of the best packet and with $\rho^{J+1}<\beta$, and assume $\gamma\rho\le\beta$ and $\gamma^2\le\beta$.

For $k$ copies use $U=B^{\otimes k}$, $\Pi=P^{\otimes k}$ and $E=\sum_i A_i^{\otimes k}$. Write its Perron eigenvalue $\lambda=1+\delta$. The tensor norm, $\Pi U=\Pi$, and nonnegativity imply $0\le\delta\le C\rho^k$. For $\lambda\ge1$ the complementary resolvent has exactly the series
$$
S_\lambda=\sum_{g\ge0}\lambda^{-g-1}(U^g-\Pi),\qquad
\|S_\lambda\|_h=O(\log(k+1)).
$$
Indeed each summand before the scalar is bounded by $\min(2,C_0 k\theta^g)$, by telescoping the tensor difference. A Perron eigenvector has nonzero projection on $\Pi$: zero projection would solve $v=S_\lambda Ev$, impossible for sufficiently large $k$. Normalize the projection to $r^{\otimes k}$ and bracket against $\ell^{\otimes k}$. Solving the complementary equation by a Neumann series gives
$$
\delta=\sum_{j=1}^J\langle E(S_\lambda E)^{j-1}\rangle
+O((\log(k+1))^J\rho^{(J+1)k}).
$$

In each complementary resolvent truncate the gap to $g<C_1k$. Choose $C_1$ large enough that $k\theta^{C_1k}$ beats $\beta^k$, so the discarded tails are smaller than the claimed error. Expanding every retained $U^g-\Pi$ gives a signed sum. Without a $\Pi$ insertion the pairing is the exact $k$-th power of the single-copy packet weight. With any insertion it is a product of at least two such $k$-th powers (each piece begins and ends with a defect), hence at most $\gamma^{2k}$. There are $O(k^{J-1})$ terms. The only one larger than the error scale is the unique best packet, with scalar prefactor $\lambda^{-b}$ where $b$ counts its internal gaps plus their number. The discrepancy of the prefactor from 1 is $O(\rho^k)$ because $b$ is fixed, so it costs at most $(\gamma\rho)^k$. Consequently
$$
\lambda=1+\gamma^k+O(k^{J-1}\beta^k).
$$
The exponential gap $\rho^{J+1}<\beta$ absorbs the logarithmic factor in the omitted tail. There is no assumption of a uniform spectral gap for the perturbed tensor transfer.

The Perron base also describes the ordinary labeled width limit for all sufficiently large fixed $k$, not merely a limsup. To see this, any eigenvalue $z$ with $|z|\ge1$ obeys the same scalar projection equation with $z$ in place of $\lambda$, since the complementary series still has $O(\log k)$ norm. It first gives $|z-1|=O(\rho^k)$. On a disk of that radius the differentiated series is $O((\log k)^2)$ (split again at $g\asymp \log k$), so the scalar right side of the $\delta$ equation is a strict contraction there. Thus there is a single eigenvalue of modulus at least one, and the elementary rank-one Schur complement shows it is simple. For each such fixed $k$ the trace then has unit leading coefficient as width grows.

## The two verified applications

The [depth-four certificate](https://github.com/eliottcassidy2000/math/commit/387b9cfb68191dbcf38d27fe3e41c56d1bbee2f3) supplies $\rho=.97$, $\beta=.790$, and the unique word $\mathtt{200}$ with $\gamma=.8$. The [depth-five certificate](https://github.com/eliottcassidy2000/math/commit/5196d63495c43c142b58e94cf6dab937a450e263) supplies $\rho=.98$, $\beta=.795$, and $\mathtt{0200}$ with $\gamma=.8$. All these parameters bound *projector pairings over arbitrary packet lengths*, not just measured finite-width ratios. Both have $\ell h=1$ because the Perron left support meets unchanged weight coordinates. The computed small weighted error for a fixed preferred power implies geometric decay: $(B^m-P)^t=B^{mt}-P$, and the intervening preferred powers are nonexpanding.

The certificate inequalities for the discarded orders are exact rational comparisons: $.97^8<.790$, $.98^{12}<.795$, and $.8(.97)<.790$, $.8(.98)<.795$, $.8^2<.790$. Thus take $J=7$ and $J=11$, respectively. The best packet before absorbing the spectral parameter gives $\lambda^{-2}(4/5)^k$ and $\lambda^{-3}(4/5)^k$, respectively, because the second packet contains one preferred symbol inside its three defects. The minimizer counts at finite width need not be known sharply in order to obtain either pressure expansion.
