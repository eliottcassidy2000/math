# One thin interval and a one-sided inequality

**PROVED reduction.** At order 160 the entire signed Fourier cancellation problem can be tested by a **lower bound on positive weighted counts** in a single thin interval of nonzero gaps, repeated on a geometric progression. No count of smaller gaps is needed in the fine statistic. The comparison is with a specified smooth density, for the same independent tuples. There is no assumption that the density is constant.

Write $\lambda=C=1.00048586889179\ldots$ for [Cassidy's calibrated constant](../cassidy_tournament_20261229/ANGLE.md) and $\beta=2\delta=0.00612172089\ldots$. Only $1<\lambda<2$ and $0<\beta<1$ will be needed. Set $c=1/8$. At $R=\lambda^k$, $k=0,1,2,\ldots$, the interval is
$$
       \boxed{ \frac cR < |\Delta| < \frac{c\lambda^2}R .}             \tag{1}
$$
Its width relative to its left endpoint is $\lambda^2-1\approx0.000972$. The exact cancellation in this reduction is between dilations. Proving that the arithmetic count never falls too far below the comparison remains **OPEN**.

## The statistic

Use the [smooth bands and fixed-order normalization](../cassidy_same_shells_20261229/BANDS.md) with $p=2q$, $q\ge80$ fixed. For dyadic $M\ge1$ set
$$
 a_m=\phi(m/M)r_2(m)m^{-3/4},\qquad
 S_M(t)=\sum a_m e(t\sqrt m),\qquad e(t)=\exp(2\pi i t).
$$
Form a positive finite measure $\nu_M$ by putting mass $\prod_{i=1}^p a_{m_i}$ at
$$
           \Delta=\sum_{i\le q}\sqrt{m_i}-\sum_{i>q}\sqrt{m_i}.
$$
Use only ordered tuples for which no nonempty subset of the $m_i$ has square product. One may also require $|m_i-m_j|>M^{1/2-1/p}$ for every distinct pair of positions, making the choice consistently in both terms. The [square-class deletion proof](../cassidy_same_shells_20261229/SQUARES.md#overlaps-of-the-restrictions) applies to this single spectral list, including pairs across the sign partition since the two coefficient envelopes coincide. Write $B_M(t)=\int e(tu)d\nu_M(u)$, which is real and even.

Choose any fixed real even smooth $\chi$ equal to one on $[-1/8,1/8]$, supported in $(-1/4,1/4)$ and between zero and one. Use the Fourier transform with negative sign. Put
$$
                  g_M=\widehat\chi*\nu_M.
$$
This is a smooth reference function based solely on low frequencies. Its sign is not assumed. Put $H(x)=(1-|x|/c)_+$ and
$$
 h(x)=H(x)-(1+\lambda)H(x/\lambda)+\lambda H(x/\lambda^2).
$$
The even function $h$ is zero unless $c<|x|<c\lambda^2$. On the positive axis it is the piecewise linear tent of height $\lambda-1$ at $c\lambda$. In particular $h\ge0$.

Fix $0<\delta_0<\delta$ and let
$$
 \mathcal M(R)=\{M\text{ dyadic}:R^{4\delta_0/(q-13)}< M
                                      <R^{1-2\delta_0/(q-3)}\}.
$$
Define
$$
 \mathcal D_N(R)=\sum_{\substack{M\in\mathcal M(R)\\M\le N}}\sqrt M
   \left(\int h(Ru)g_M(u)\,du-\int h(Ru)\,d\nu_M(u)\right).          \tag{2}
$$

**Theorem.** The target $Y_p(X)\ll X^{1+\beta}$ of the band proof at all large radius scales $X$ holds if and only if
$$
                  \boxed{\mathcal D_N(\lambda^k)\ll \lambda^{k\beta}} \tag{3}
$$
uniformly in $k\ge0$ and upper limits $N\ge1$. Here (3) means a **one-sided upper bound** on the displayed deficit. No absolute value or positive part is taken inside the sum. The implication from the moment actually bounds both signs. The upper limits are used to avoid assuming growth control at future scales in the reverse implication. At a fixed scale there are only finitely many distinct choices.

## Physical normalization

To avoid a conflict with squared radius, use $X$ here for a radius. Put
$$
 A_N(t)=\sum_{M\le \min(N,|t|)}\sqrt M |S_M(t)|^p,\quad
 B_N(t)=\sum_{M\le \min(N,|t|)}\sqrt M B_M(t),\quad
 L_N=\sup_{X\ge1} X^{-1-\beta}\int_X^{2X} A_N(t)\,dt.
$$
All band sums are dyadic. $L_N$ is finite for fixed $N$ by the trivial finite sum bound. For every small $\eta>0$ and $\epsilon>0$, the deletion argument and Young's inequality give
$$
 |B_M(t)-|S_M(t)|^p|
       \le \eta |S_M(t)|^p+C_{\eta,p,\epsilon}M^{-1/2+\epsilon} .    \tag{4}
$$
Indeed the error terms are bounded by $O_{p,\epsilon'}(M^{\epsilon'}M^{-j/(2p)}|S_M|^{p-j})$, $1\le j\le p$, with $\epsilon'$ arbitrarily small. This is a pointwise estimate using the spectral version, so it holds even outside the original integration window. It follows that $|B_N-A_N|\le\eta A_N+O(|t|^\epsilon)$ on $|t|\ge1$. The same estimate holds on any subset of the bands.

We use the elementary short-radius estimate
$$
 \sqrt M\int_{1/8\le |t|\le K M}|S_M(t)|^p\,dt
                          \ll_{K,p,\epsilon} M^{1+\epsilon}           \tag{5}
$$
for fixed $K$. Indeed the [radial Poisson formula](../cassidy_same_shells_20261229/SQUARES.md#two-descriptions-one-expansion) gives
$|S_M(t)|\ll_{K,\epsilon} M^\epsilon(1+|t|/\sqrt M)/\sqrt{|t|}$
in this range. For $|t|\ge2$ group the squared norms with radii comparable to $|t|$ in strips of width $1/\sqrt M$, with $O(1+|t|/\sqrt M)$ integers per strip. The Bessel weights decay to any order in the strip index. For $1/8\le |t|\le2$ the bounded radii cost $O(1)$ and the origin is negligible. More explicitly, outside comparable radii the phase $t|x|-x\cdot y$ after rescaling $x=\sqrt M u$ has gradient at least a constant times $\sqrt M(|t|+|y|)$, so the omitted lattice sum decays to arbitrary order. Thus the supremum in (5) is subpower. For two powers integrate against a smooth majorant on $[-KM,KM]$. Frequency spacing $\gg1/\sqrt M$ bounds the Fourier row sums after dividing by $M$ by a constant, and $\sum a_m^2\ll_\epsilon M^{-1/2+\epsilon}$. This proves (5).

Consequently $\sup_N L_N<\infty$ is equivalent to the band target. Cover comparable intervals by finitely many dyadic windows, using (5) for the boundary bands where $M$ and $|t|$ are comparable. The original smooth weight is at least one on $[3/4,9/4]$ and supported in $(1/2,3)$. This argument also permits restricting the original radii to powers of two.

## An exact inverse with positive coefficients

Use
$$
 \Psi(s)=c\left(\frac{\sin\pi c s}{\pi c s}\right)^2,\qquad
 F_N(R)=R^{-1}\int_{\mathbb R}\Psi(t/R) B_N(t)\,dt,\qquad
 (TF)(R)=F(R/\lambda).
$$
The Fourier transform of $\Psi$ is $H$ by convolving two interval indicators. Define
$$
                   D_N=(1-T)(\lambda T-1)F_N .
$$
The transform of the resulting physical kernel in $t$ is exactly $-h(Ru)$. This identity explains the sign of the required deficit. Each of the three kernels is bounded in modulus by $O_\lambda(R^{-1}(1+|t|/R)^{-2})$.

For fixed $N$, $F_N$ is bounded at infinity and $O_N(R)$ at zero since $B_N$ vanishes on $(-1,1)$. On the geometric progression,
$$
       F_N(R)=\sum_{i\ge0}\sum_{j\ge1}\lambda^{-j}
                              D_N(\lambda^{j-i}R).                  \tag{6}
$$
The inverse of $1-T$ sums toward zero, and that of $\lambda T-1$ sums toward infinity. Both identities follow by telescoping. Absolute convergence follows from $D_N(R)=O_N(R^\beta)$ at all scales. The operator norm bound on functions divided by $R^\beta$ is
$$
        K_\lambda=\frac1{(1-\lambda^{-\beta})(\lambda^{1-\beta}-1)}.
$$
Every coefficient in (6) is positive, so an upper bound alone transfers. The constant becomes large as $\lambda$ approaches 1.

For the rest of the proof write $\|V\|_+=\sup_{k\in\mathbb Z}\lambda^{-k\beta}[V(\lambda^k)]_+$. Dyadic integration of the kernel majorant, using (4) with $\epsilon<\beta$, gives
$$
   |D_N(R)|+|F_N(R)|\ll (1+L_N)R^\beta,\qquad
                    L_N\ll 1+\|F_N\|_+ .                            \tag{7}
$$
For the second inequality take $X\le R<\lambda X$ on the progression. The positive kernel is bounded below on $[1/\lambda,2]$. Use $B_N\ge A_N/2-O(|t|^\epsilon)$ everywhere on its support. The estimates hold uniformly in $N$.

## Restricting to the unresolved scales

For any $\gamma>0$,
$$
       |D_N(R)-\mathcal D_N(R)|
                 \le (C_\gamma+\gamma L_N)R^\beta                 \tag{8}
$$
for all real $R>0$, setting $\mathcal D_N=0$ below one.

To see this, first keep only the bands of $\mathcal M(R)$ in the integral defining $D_N$. The contribution of the omitted bands from $|t|>K R$ is bounded by
$O((1+L_N)K^{\beta-1}R^\beta)$ by (4) and summing dyadic intervals. From $|t|<R/K$ it is $O((1+L_N)K^{-1-\beta}R^\beta)$. These estimates also hold when a tail reaches below one, since $A_N,B_N$ vanish there. Choose $K$ sufficiently large. On the remaining comparable intervals take any $\delta_0<\delta_1<\delta$. For sufficiently large $R$ depending on $K$, an omitted $M$ with $M\le |t|$ is in an [unconditional endpoint range](../cassidy_same_shells_20261229/BANDS.md#more-of-the-160th-moment-is-controlled) at a comparable dyadic radius with parameter $\delta_1$, or is comparable to $|t|$. The strict slack absorbs fixed dilation factors at both ends. Apply that estimate and (5), then (4), to get $O_K(R^\beta)$ after division by $R$. For bounded $R$ the comparable region has only boundedly many bands, and is empty if $KR<1$.

For each kept band replace the factor $\mathbf1_{|t|\ge M}$ by $1-\chi(t)$. The cost summed with the kernel majorant is at most
$$
     O_\epsilon\left(R^{-1}\sum_{M\le R}M^{1+\epsilon}\right)
                         =O_\epsilon(R^\epsilon)
$$
for $R\ge1$ by (4) and (5). Fourier transformation now gives exactly (2). This proves (8).

If the target holds, (7) and (8) give (3). Conversely (3), (6), (7) and (8) give
$$
                   L_N\le C'(1+K_\lambda(C_\gamma'+\gamma L_N)).
$$
Choose $\gamma$ small enough to absorb the last term, giving a uniform bound for all $N$. This proves the theorem.

**Boundary.** The main term of the positive count can be much larger than the permitted deficit. Positivity alone yields no such lower bound. The [earlier local limit](../cassidy_concentration_20261229/FOURIER.md) explains a leading cancellation at comparable frequency and radius. Its error is far too large for (3).
