# A power saving after the thirteen cancellations

**PROVED using Heath-Brown's derivative estimate and the disk band estimates below.** At $R=M^{41/40}$ the exponent $77/40=1.925$ in the [smoothed fourteen counts](../cassidy_near_zero_20261229/EXPANSION.md) can be replaced by
$$
 \boxed{\quad \frac{77}{40}-\frac{29}{143850}
          =\frac{1107529}{575400}=1.924798401112269\ldots\quad}       \tag{1}
$$
with an arbitrarily small epsilon as before. This applies to each individual remainder as well as to the signed sum. It also bounds the normalized positive band moment. The target on this scale is $(41/40)\beta=0.006274763922469\ldots$ with $\beta=2(1-\rho)$. The gap is large.

## A family of estimates

Let $M\ge2$ be dyadic, $R\ge M$, $Q=R/M$ and $s=\log Q/\log M$. Use the same smooth cutoff $\phi$ as in [the band proof](../cassidy_same_shells_20261229/BANDS.md). Set
$$
 S_M(t)=\sum_{m\ge1}\phi(m/M) r_2(m)m^{-3/4} e(t\sqrt m),
 \qquad e(x)=\exp(2\pi i x).
$$
Use the actual representation numbers of the integer plane, including signs and order. For each fixed integer $k\ge3$ put
$$
 a=\frac2{(k-1)^2(k+2)},\quad
 L=\frac{3k-2}{k(k-1)(k+2)},\quad b=\frac12-L,\quad
 g_k(s)=\frac{s-a}{b}-2s=\frac{2sL-a}{b}.
$$
For any fixed $p=2q\ge 16$,
$$
 \frac{\sqrt M}{R}\int_R^{2R}|S_M(t)|^{2q}\,dt
 \ll_{k,q,\epsilon} R^\epsilon
  \left(1+M^{-1/2}Q^{q-2}+Q^{q-3} M^{-g_k(s)}\right).               \tag{2}
$$
At $q=80$ the right side also bounds the errors just described.

For $0<s\le1/40$ one may uniformly replace the parenthesis by
$$
                      M^{(q-3)s-12s^3}.                              \tag{3}
$$
The leading saving obtainable from these $g_k$ as $s\downarrow0$ is $16s^3+O(s^4)$. Differentiating a fixed small number of times would give **no** saving in that limit. The family length increases as the radius approaches the band.

## Counting the high values before integrating

For $T\ge M$ and $V\ge1$ let $m$ count $M^{-1/2}$-separated arguments in $[T,2T]$ where $|S_M|\ge V$. The [reciprocal Gram calculation](../cassidy_concentration_20261229/TURN.md#large-values-at-one-width) gives
$$
 m\ll_{k,\epsilon} T^\epsilon
 \left(\sqrt M V^{-2}+T M^{a/b}V^{-2-2/b}\right).                   \tag{4}
$$
Here the coefficients cost $M^{o(1)}$ by the divisor bound. The length of the support is comparable to $M$, and one can split the smooth band into two dyadic intervals. To see that the earlier calculation for orders 8 and 9 applies at the much higher orders needed here, the sole order-dependent input is [Heath-Brown, Theorem 3 and (5)–(6)](https://arxiv.org/pdf/1601.04493#page=4), valid for **every** fixed $k\ge3$. At a time difference $z$ with $D=|z|/\sqrt M\gg1$, the Poisson transformation in that calculation gives a sum with bounded variation weight, divided by $\sqrt D$, over $\ell\asymp D$ with phase $MD^2/(4\ell)$. Its derivative of each order $j\ge3$ has magnitude comparable to $MD^{1-j}$ with constants depending only on $j$ and the support. On dyadic subintervals the theorem thus applies with length parameter comparable to $D$ and phase parameter comparable to $MD$. It bounds the normalized correlation by $O_{k,\eta}(M^aD^{b+\eta})$. Bounded $D$ away from zero costs $O(1)$.

In the [Gram inequality](../cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale), group arguments into intervals of length
$\sqrt M(cV^2 M^{-a}T^{-2\eta})^{1/b}$.
Choose $c$ small, absorbing coefficient losses in $T^\eta$. The far correlations then cost at most half the left side. The near correlations cost $O(T^\eta\sqrt M)$ per row by spacing. This gives (4) after counting the intervals and choosing $\eta$ small. At $V=M^{1/80}$ the old choice had $D$ of order $M^{1/20}$. At $k=22$ it can reach $M^{14443/287700}$ up to arbitrarily small losses.

A maximal separated set covers the superlevel set by intervals of length $2/\sqrt M$. Values below 1 cost $O_\epsilon(T^\epsilon)$ in the normalized integral by the second moment, using spacing of the frequencies $\sqrt m$ and $\sum |a_m|^2\ll M^{-1/2+\epsilon}$ for the coefficients of $S_M$. For the other dyadic heights multiply (4) by $O(V^{2q}/T)$. Both resulting powers of $V$ are positive since $b\ge 1/2-7/30$. By the [physical disk band bound](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs), $V\ll_\eta T^\eta (T/M)^{1/2}$. Taking $\eta$ sufficiently small and summing proves (2) at $R=T$, since the two terms at the top are
$$
       \frac{\sqrt M}{T}(T/M)^{q-1},\qquad
       M^{a/b}(T/M)^{q-1-1/b}.
$$
This last height cutoff uses the physical and spectral copies of $r_2$ together. The improvement over using a sixth moment comes from the frequency of the high values.

## Passing through the thirteen terms

Use the [earlier expansion](../cassidy_near_zero_20261229/EXPANSION.md) with $q=80$, all 160 square classes independent, and the **common smooth average** of the tent scale $c$ inside $(1/8,\lambda/8)$, where $\lambda$ is Cassidy's constant. In detail $J_i$ is the weighted count at the gap $\Delta=\sum_{j\le80}\sqrt{m_j}-\sum_{j>80}\sqrt{m_j}$ against $h(\lambda^{-i}R\Delta)$, with the same coefficient in every slot. Write $b_i$ for the positive coefficients in
$\prod_{j=0}^{12}(1-\lambda^{-2j-1}z)=\sum_{i=0}^{13}(-1)^i b_i z^i$.
Retain the **exact** origin coefficients $A_j(M)$ from that expansion. For $0\le i\le13$,
$$
 \sqrt M J_i=\frac{M^{40}}R\sum_{j=0}^{12}
   \frac{A_j(M)\lambda^{(2j+1)i}}{(R\sqrt M)^{2j}}
  +O_{k,\epsilon}\!\left(R^\epsilon
      (1+M^{-1/2}Q^{78}+M^{a/b}Q^{79-1/b})\right).                 \tag{5}
$$
Indeed the Taylor remainder around zero and the part from $1/8$ to $M$ already cost $O_\epsilon(R^\epsilon)$. Outside, the [pointwise square-class comparison (4)](../cassidy_near_zero_20261229/TENT.md#physical-normalization) permits using (2) with the absolute value of the restricted polynomial in place of the full power. On dyadic intervals $[T,2T]$, $T\ge M$, multiply its bound by $O((T/R)(1+T/R)^{-100})$ from the smooth Fourier transform. Each term grows as a nonnegative power of $T$ less than 80 before this multiplier, for small epsilon. Summation gives (5). Multiplying by $(-1)^i b_i$ and summing cancels all thirteen terms. No transfer to individual remainders for a sharp choice of $c$ is used.

## Exact exponent choices and the endpoint

At $s=1/40$, $k=22$ gives $a=1/5292$, $b=685/1386$, $g=29/143850$. The first power term has exponent $29/20$, so the second gives (1). This $k$ maximizes $g_k(1/40)$ among the displayed family. The [exact computation](powers.py) compares $3\le k\le100$. For $k\ge101$ drop $a$ and use $L<3/101^2$.

For (3) put $y=1/(2s)\ge20$, $k=\lceil y\rceil+2$ and $v=k-y\in[2,3)$. Then
$$
 \frac{g_k(s)}{s^3}=
 \frac{16y^2(k^2+(2v-5)k+2)}
      {(k-1)(k^3+k^2-8k+4)}.
$$
The denominator is at most $k^4$. If $v\le5/2$ the ratio is at least $16(20/22.5)^2(21/22)>12$, while if $v\ge5/2$ it is at least $16(20/23)^2>12$. The first power term fits since $s+12s^3<1/2$. To ensure **uniform constants** for a given epsilon, first use the earlier sixth-moment bound $O_\eta(R^\eta Q^{q-3})$ when $12s^3\le\epsilon/2$. On the rest only finitely many orders are needed. Asymptotically $g_k(s)>0$ requires $s>k/((k-1)(3k-2))$, hence $1/k=O(s)$. With $x=1/(sk)$ we have $g_k(s)=s^3(12x^2-4x^3)+O(s^4)$ uniformly for those $k$. The maximum of the cubic for $x\ge0$ is 16 at $x=2$.

There is a strict, small extension of the unconditional high-frequency interval in [BANDS](../cassidy_same_shells_20261229/BANDS.md#more-of-the-160th-moment-is-controlled). Take
$$
 z=0.00612172089997,\qquad s_*=\frac z{77-z}+10^{-13}.
$$
At $s_*$ the old power exceeds $\beta(1+s_*)$. The new exponent $77s_*-g_{6291}(s_*)$ is strictly below that target by more than $3.3\cdot10^{-13}$, using the [certified interval for $\rho$](../cassidy_tournament_20261229/angle.out). Both nonconstant exponents in (2) minus $\beta(1+s)$ increase with $s$ at this $k$, so the strict saving is uniform on $0\le s\le s_*$. Taking epsilon sufficiently small and summing over dyadic $R^{1/(1+s_*)}\le M\le R$ gives the full $O(R^{1+\beta})$ budget there, including the endpoint. A smooth weight on $[R/2,3R]$ is covered by a bounded number of such intervals with comparable $T$, using the short-radius estimate for $T<M$. Constants for the large derivative orders can be very large.

**FINITE-EXACT.** Run `python3 -B powers.py | diff -u powers.out -` here for [the rational checks](powers.out).

**OPEN.** Even the order-160 target over the remaining bands would provide just one finite-order discrepancy estimate. Hardy's $P(x)=O_\epsilon(x^{1/4+\epsilon})$ needs control at unbounded orders in [this formulation](../cassidy_concentration_20261229/MIXED.md). The power of $Q$ in the estimate still grows linearly in $q$. Changing derivative order alone cannot rectify this.
