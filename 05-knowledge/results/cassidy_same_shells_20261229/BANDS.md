# The 160th moment on adjacent shells and on the actual Fourier bands

**PROVED.** At any fixed even order $p=2q\ge4$, the positive imbalances on the [aligned grid](../cassidy_concentration_20261229/MOMENTS.md) control the sum of the [mixed moments](../cassidy_concentration_20261229/MIXED.md) over **all** frequency bands, with no logarithmic loss on the high values. The reverse estimate loses a power of the logarithm. Thus one can work on either side at order 160, without increasing the order or taking an unbounded sequence first. The required concentration estimate at that order on the remaining range is **OPEN**.

There are also unconditional enlargements of the ranges where the $160$th moment is controlled. The bounds below use the actual disk both to recover the band and to limit its physical size.

## Normalization and estimates

Let $X$ be a sufficiently large power of two, $R=\sqrt X$, $A(x)=\#\{(a,b)\in\mathbb Z^2:a^2+b^2\le x\}$, $P=A-\pi x$, $Q(x)=R^{-1/2}P(x)$ and $F(t)=t^{-1/2}P(t^2)$ for $t>0$, zero otherwise. Take $L,H$ and the dyadic widths and centers $(h,y)$ of [the sixth moment](../cassidy_concentration_20261229/MOMENTS.md), with $\delta=1-\rho$. Write
$$
 d_h(y)=2Q(y)-Q(y-h)-Q(y+h),\qquad
 E_p(X)=\sum_{h,y}[d_h(y)]_+^p .
$$
The normalized second difference of the raw count is exactly $d_h$. Write $E_p^*(X)$ for the sum of $E_p(X')$ over dyadic $X/32\le X'\le64X$, with each energy using its own normalization.

Use the smooth cutoff, kernel and weight $\phi,\Phi,w$ in [the mixed estimate](../cassidy_concentration_20261229/MIXED.md), so $w$ is supported in $(1/2,3)$ and $w\ge1$ on $[3/4,9/4]$. Set
$$
 \begin{aligned}
 S_M(t)&=\sum_{m\ge1}\phi(m/M)r_2(m)m^{-3/4}e(t\sqrt m),\\
 K_M(t)&=\sqrt M\,\Phi(\sqrt M t),\qquad D_M=2\pi e(3/8)\,K_M*F,\\
 Y_p(R,M)&=\sqrt M\int w(t/R)|S_M(t)|^p\,dt,\qquad
 Y_p(R)=\sum_{\substack{1\le M\le R\\ M\ \mathrm{dyadic}}}Y_p(R,M).
 \end{aligned}
$$
Here $e(v)=\exp(2\pi i v)$. By (3) of the mixed estimate, $D_M=S_M+O_\eta(R^{-1/2+\eta})$ on the support of $w(t/R)$. Thus $Y_p(R,M)$ and $R\sqrt M\,H_q(R,M)$ each bound the other up to a constant and additive $O_{p,\eta}(R^{3/2-p/2+\eta})$. This follows by splitting at twice the error in the approximation. We prove
$$
 \boxed{\begin{aligned}
 Y_p(R)&\ll_{p,\epsilon} E_p^*(X)+R^{1+\epsilon},\\
 E_p(X)&\ll_{p,\epsilon} (1+\log R)^p Y_p(R)+R^{1+\epsilon}.
 \end{aligned}}                                                     \tag{1}
$$
For $R$ between consecutive powers of two the [truncated formula](https://arxiv.org/pdf/math/0411537#page=5) used in that estimate works unchanged, taking the largest dyadic cutoff $M_0\le R$ in the telescoping sum. No special mesh phase is required. The estimates give identical critical exponents after allowing arbitrarily small power losses. For an exact fixed allowance $R^{1+2\delta}$, the logarithm must still be paid in the reverse direction.

## The sign restriction gives a strict contraction

For all grid calculations below use the common widths from $l=4L$ through $H_0=H/8$. At the comparable squared radii in $[X/16,32X]$, every needed pair $(h,y)$ with $h$ in that range is tested in $E_p^*(X)$, by using a block $X'\le y\le2X'$ in the list. Normalizations differ by bounded factors. Take $X$ large enough that $H_0\ge2l$.

Write $a_h(i)=[d_h(ih)]_+$ and $n_h(i)=[-d_h(ih)]_+$. On sequences put
$$
                Tu(i)=u(2i-1)+2u(2i)+u(2i+1).
$$
The exact identity for second differences gives $T n_h\le n_{2h}+T a_h$. For nonnegative $u$,
$$
    \|Tu\|_p^p\ge 2^p\sum_{i\ {\rm even}}u(i)^p+
                           2\sum_{i\ {\rm odd}}u(i)^p\ge2\|u\|_p^p .
$$
The upper operator bound $\|Tu\|_p\le4\|u\|_p$ is immediate by the triangle inequality. Consequently
$$
          \|n_h\|_p\le 2^{-1/p}\big(\|n_{2h}\|_p+4\|a_h\|_p\big).      \tag{2}
$$
Here and below finite intervals can be used. For a chosen interval of children, truncate $n_h$ to it and take all parents within distance $h$ of that interval. The positive terms need only children within distance $2h$. Enlarging through all coarser scales costs at most $2H_0$ in distance. Convolution in the scale index with the summable geometric weights of (2) controls the sum of the negative $p$th powers by the corresponding positive sum and the coarsest negative $p$th powers. In particular the constant is independent of the number of scales.

## Initial values at the coarsest spacing

We need the following bound at grid points $y$ divisible by $H_0$ in $[X/10,20X]$:
$$
                  \sum_y |Q(y)|^p\ll_p R+E_p^*(X).                 \tag{3}
$$
We give the averaging details because pointwise worst-case bounds at each width would lose logarithms here. All intermediate arguments can use a fixed enlargement of the indicated interval by $10H_0$.

First, any interval of length comparable to $H_0$ has mean $Q=O_\delta(1)$ in this region by [the first mean](../cassidy_tournament_20261229/BLOCKS.md#an-unconditional-first-mean). For $0\le u\le2l$, monotonicity gives $Q(t)\le Q(t+u)+O(1)$, since $l\asymp\sqrt R$. Starting at $y$, replace $Q$ by its two neighboring values averaged plus $a_h/2$, successively at spacings $H_0,H_0/2,\ldots,l$. At spacing $h$ the centers before taking that step are $H_0/h$ equally weighted signed sums of the previous steps plus $y$. They have spacing $4h$ when there is more than one. The final endpoints have spacing $2l$, so the forward intervals of length $2l$ tile an interval of length $4H_0$. This bounds their average from above by $O_\delta(1)$. At any one step the averages of $a_h$ over the intermediate centers have $\ell^p$ norm over $y$ at most
$$
                         C(h/H_0)^{1/p}\|a_h\|_p .
$$
Indeed apply Jensen's inequality and use that each center is within $2H_0$ of the coarse $y$, hence occurs for at most five choices. The geometric weights sum to a constant depending on $p$, so Hölder gives the positive part of (3), using $O_\delta(R)$ coarse centers.

For the lower bound interpolate $Q$ on each $[y,y+H_0]$ at successive dyadic midpoints through spacing $l$. Each new midpoint is bounded above by its linear interpolation plus $a_h/2$. Thus the resulting piecewise linear function is bounded above by the initial chord plus nonnegative triangular functions of heights $a_h/2$, each of base $2h$. Its average is the average of the two endpoint values plus an error bounded above by sums of $(h/H_0)a_h/2$. To apply the first mean directly to $Q$, one can instead average the right endpoints of the $l$-cells. These dominate the mean of $Q$ up to $O(1)$ by monotonicity. The triangular contributions have the same averages since the functions are linear on those cells and vanish at the coarse ends. With $m=H_0/l$ the resulting inequality is
$$
 -O_\delta(1)\le
      \frac{m-1}{2m}Q(y)+\frac{m+1}{2m}Q(y+H_0)
      +\sum_{h<H_0}\frac{h}{2H_0}
               \sum_{\substack{ih\in(y,y+H_0)\\ i\ {\rm odd}}} a_h(i).
$$
The first coefficient is at least $1/4$. Apply the preceding positive estimate at $y+H_0$ and again Jensen with bounded overlap at each scale. This proves (3). It also bounds the coarsest signed differences inside the interval. By (2) we get
$$
 \sum_{h=l,\ldots,H_0}\ \sum_{ih\in[X/9,17X]} |d_h(ih)|^p
                         \ll_p R+E_p^*(X),                        \tag{4}
$$
where widths double from $l$ onward. The buffer intervals absorb the expansions just described.

## From positive shell data to all bands

Interpolate $Q$ at spacing $l$ in the squared variable. The interpolant equals the coarse linear interpolant plus the sum over $l\le h<H_0$ of the midpoint corrections
$$
         \sum_{i\ {\rm odd}}\tfrac12d_h(ih)\,\psi((x-ih)/h),
                       \qquad \psi(z)=[1-|z|]_+ .
$$
The coarse interpolant is a similar sum with $h=H_0$ and coefficients $Q(iH_0)$. Multiply after composition with $x=u^2$ by a smooth cutoff $\xi(u/R)$ supported strictly inside $(1/3,4)$ and equal to $(u/R)^{-1/2}$ on $[0.45R,3.2R]$ in $u$. Denote the resulting function by $F_l$. Only grid coefficients counted in (3)–(4) can occur. The disk changes by $O_\eta(lR^\eta)$ in a step of length $l$ in squared radius, since $r_2(n)\le4d(n)$. Hence $F_l-F=O_\eta(R^\eta)$ where the cutoff agrees with the required factor. Rapid decay of the kernel outside this region gives, on the support of $w(t/R)$,
$$
                      S_M(t)=2\pi e(3/8)(K_M*F_l)(t)+O_\eta(R^\eta).
$$

For one width $h$ let $f_h$ be the corresponding part of $F_l$, with coefficient sequence $c_h$. Bounded overlap of triangles and the change of variable $x=u^2$ imply
$$
 \|f_h\|_p+(h/R)\|f_h'\|_p\ll_p(h/R)^{1/p}\|c_h\|_{\ell^p}.
$$
The derivative is taken off finitely many corners, with the estimate valid by absolute continuity. Since $\int\Phi=0$, translation by $v$ costs at most $\min(2\|f_h\|_p,|v|\|f'_h\|_p)$ in the convolution. Thus for $\theta=h\sqrt M/R$
$$
 M^{1/(2p)}\|K_M*f_h\|_p\ll_p
      \min(\theta^{1/p},\theta^{1/p-1})\,\|c_h\|_{\ell^p}.
$$
The kernel on the two dyadic scale indices has uniformly bounded row and column sums. Applying weighted Hölder in $h$ and summing in $M$ bounds the total of $\sqrt M\|K_M*F_l\|_p^p$ by (3)–(4). Where $|S_M|$ exceeds twice the approximation error it is controlled by this convolution. The rest costs at most $O_{p,\epsilon}(R^{1+\epsilon})$ in all by [the band second moment](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs), taking $\eta$ sufficiently small for fixed $p$. This proves the first inequality of (1).

## From the bands to the grid

The telescoping formula of [the mixed argument](../cassidy_concentration_20261229/MIXED.md) gives
$$
 Q(x)=\pi^{-1}(x/X)^{1/4}
         \Re\left(e(-3/8)\sum_{M\le R} S_M(\sqrt x)\right)+O_\eta(R^\eta)
$$
uniformly at all shifted grid points. The real cosine is crucial here. For an individual band put $G_M(x)=(x/X)^{1/4}S_M(\sqrt x)$ and $s=R/\sqrt M$.

At any set of centers $t$ in $[0.9R,1.6R]$ separated by $c/\sqrt M$, each of $S_M(t)$ and $M^{-1/2}S'_M(t)$ has summed $p$th powers $\ll_{p,c}Y_p(R,M)+O_p(R^{-10})$. Indeed convolve with a smooth reproducing multiplier equal to one over the band, or its scaled derivative. Hölder gives a pointwise majorant by the convolution of $|S_M|^p$ with $C_j\sqrt M(1+\sqrt M|v|)^{-j}$. Summation over centers gives a kernel bounded by $O_{j,c}(\sqrt M)$, and outside $[3R/4,9R/4]$ rapid decay beats the trivial global polynomial bound. This proves the sampling estimate.

If $h\ge s$, apply the estimate to each shifted list of square roots of the centers. If $h<s$, use
$$
 |b_h(G_M;y)|\le 2h\max_{|x-y|\le h}|G_M'(x)|,\qquad
 s|G_M'(x)|\ll |S_M(\sqrt x)|+M^{-1/2}|S'_M(\sqrt x)|.
$$
As in [the sixth moment](../cassidy_concentration_20261229/MOMENTS.md#sampling-at-either-side-of-the-natural-width), split the maximizing points into $\lceil4s/h\rceil$ lists according to center index. This costs $O(s/h)$ while the derivative saves $(h/s)^p$. For either range
$$
 \sum_y |b_h(G_M;y)|^p\ll_p
               \min(1,(h/s)^{p-1})\big(Y_p(R,M)+R^{-10}\big).
$$
Sum over the $O(\log R)$ widths and apply Hölder with cost $O_p((\log R)^{p-1})$ for summing over bands. Where the normalized second difference is no larger than twice the truncation error use the [grid second moment](../cassidy_tournament_20261229/ENERGY.md) and take $\eta$ small. This proves (1). The logarithm in this direction allows a peak to be sampled at several coarser widths.

## More of the 160th moment is controlled

**PROVED.** For every fixed $0<\delta_0<\delta$ the following ranges satisfy the moment budget **including the endpoints**:
$$
 \boxed{\begin{aligned}
 &\sum_{M\le R^{4\delta_0/67}\ \text{or}\ M\ge R^{1-2\delta_0/77}}
      R\sqrt M\,H_{80}(R,M)\ll_{\delta_0} R^{1+2\delta},\\
 &\sum_{h\le R^{1/2+\delta_0/77}}\sum_y |d_h(y)|^{160}
                             \ll_{\delta_0} R^{1+2\delta}.
 \end{aligned}}                                                     \tag{5}
$$
The first summation uses the original dyadic bands $1\le M\le R$, and also holds with $Y_{160}(R,M)$ in place of the summand. The earlier [two endpoint results](../cassidy_concentration_20261229/MIXED.md) had denominator 79 in both frequency cutoffs. Both improved ranges extend strictly into the former middle range.

**Low frequencies.** For $M\le R^{1/4096}$,
$$
                         Y_{14}(R,M)\ll_\epsilon R^{1+\epsilon}M^{-3}.
                                                                    \tag{6}
$$
Expand $|S_M|^{14}$. Each nonzero phase $\lambda$ is a signed sum of 14 square roots of integers up to $2M$. It is an algebraic integer. If the generated field has degree at most $2^{13}$, its nonzero norm implies
$$
                  |\lambda|\ge(14\sqrt{2M})^{-(2^{13}-1)}.
$$
If the degree is $2^{14}$ all sign changes occur, so both $\lambda$ and $-\lambda$ occur in the product and give the same lower bound. These cases exhaust the possibilities by successive quadratic adjunction. Thus $R|\lambda|\gg R^{1/8192}$ on this range, and rapid Fourier decay of $w$ absorbs the entire polynomial cost of the expansion. This uses the [squarefree phase mechanism from the return moments](../../../research/torus-hardy-moments.md#the-comparison-series) at a fixed larger cutoff.

For exact zero, write each integer as $dj^2$ with $d$ squarefree. Each distinct $d$ must occur at least twice. Indeed the distinct squarefree radicals are linearly independent over the rationals, by the independent sign characters of the primes in their factorizations. For completeness, adjoining prime square roots inductively doubles the degree. Otherwise a square root of the next prime would lie in the preceding field and be an eigenvector under every sign change. The products of the preceding radicals form a basis with different sign characters, so that root would be a rational multiple of one such product, impossible by prime valuations.

The absolute coefficient mass at a given $d$ is
$$
                 B_d\ll_\eta M^{-1/4+\eta}d^{-1/2},\qquad
           \sum_d B_d^2\ll_\eta M^{-1/2+3\eta}.
$$
For every partition of the 14 positions into equal-$d$ classes with sizes $j\ge2$, bound each class by $\sum B_d^j\le(\sum B_d^2)^{j/2}$. This gives (6) after the factor $R\sqrt M$. The trivial supremum $O_\epsilon(R^\epsilon M^{1/4})$ on the remaining 146 factors now costs at most
$$
                      Y_{160}(R,M)\ll_\epsilon R^{1+\epsilon}M^{67/2}.
$$
The low cutoff in (5) is below $R^{1/4096}$ since $4\delta/67<1/4096$.

**High frequencies and narrow shells.** Use (1) at $p=6$ with [the unconditional grid sixth moment](../cassidy_concentration_20261229/MOMENTS.md). It gives $Y_6(R)\ll_\epsilon R^{1+\epsilon}$. For the remaining 154 powers use [the physical upper bound](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs) $|S_M|\ll_\epsilon R^\epsilon(R/M)^{1/2}$, which requires the actual $r_2$. This costs at most $R^{2\delta_0+\epsilon}$ in the indicated high range. On the shell grid $|d_h(y)|\ll_\epsilon (h/\sqrt R)R^\epsilon$ by the divisor bound on $r_2$. The same calculation applies there. Taking $\epsilon$ sufficiently small and summing proves (5). The proof works for any fixed $q\ge80$ with 67 and 77 replaced by $q-13$ and $q-3$.

## How large the remaining budget can be with current inputs

Suppose $P(t^2)\ll_\epsilon t^{1/2+\theta+\epsilon}$ with $1/9\le\theta\le1/6$. Then for any fixed even $p\ge14$,
$$
   \sum_{h,y}|d_h(y)|^p+Y_p(R)
      \ll_{p,\epsilon} R^{1/2+(p-3)\theta+\epsilon}.                 \tag{7}
$$
In particular [Huxley's published estimate](https://doi.org/10.1112/S0024611503014485) gives $\theta=27/208$, so the unconditional exponent at $p=160$ from this argument is $4343/208$ on $R$. This is still much larger than $1+2\delta$.

To see the bound, repeat [the shell large-value proof](../cassidy_concentration_20261229/TURN.md#large-values-at-one-width) using the classical exponent pair $(2/9,11/18)$ as in [the return-grid estimate](../../../research/torus-hardy-peaks.md#how-the-square-root-phases-enter). Explicitly the kernel $K(z)$ of [the band Gram estimate](../cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale) satisfies
$$
             |K(z)|/\sqrt N\ll_\epsilon R^\epsilon |z|^{2/9}
                 \quad(c_0\sqrt N\le |z|\ll R).
$$
For $|z|\gg\sqrt N$ this is the exponent pair applied to the phase $\beta z\sqrt n$ with bounded variation weight, because $11/18-(2/9)/2=1/2$. For $|z|\asymp\sqrt N$ the second derivative estimate suffices. At small differences use the same rapid decay as before. For height $U$ take intervals of length $cU^9 R^{-10\epsilon}$ in the Gram estimate so the far part is absorbed. The resulting number at spacing $\gg1/\sqrt N$ in a radius interval of length $O(R)$ is
$$
              \ll_\epsilon R^{10\epsilon}\sqrt N
                           (U^{-2}+R U^{-11}).
$$
For the grid, use the derivative selection and subsampling of [the sixth-moment proof](../cassidy_concentration_20261229/MOMENTS.md#sampling-at-either-side-of-the-natural-width), which applies to both negative powers of $U$ above. At normalized height $V\ge1$ the selected band has $N\ll_\eta R^{1+\eta}/V^2$ and $U\gg_\eta V R^{-\eta}$ with arbitrarily small losses, by the height-dependent truncation there. Hence on all widths
$$
        \#\{(h,y): |d_h(y)|\ge V\}\ll_\epsilon R^\epsilon
             (R^{1/2}V^{-3}+R^{3/2}V^{-12}).
$$
Sum dyadically up to $R^{\theta+o(1)}$ and use the grid second moment below one. The second term never increases the exponent in (7) since $9\theta\ge1$. Finally apply (1).

These estimates depend on the same physical count at two distinct steps, first in the transfer from positive imbalances and then in the frequency cutoff at the measured height. They leave uncontrolled the required high moments between the two cutoffs of (5).
