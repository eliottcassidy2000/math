# A sixth moment on the original grid

**PROVED using the cited truncated formulas.** Use [the adjacent shells](../cassidy_tournament_20261229/ENERGY.md) with squared radius $y$, $X$ large and dyadic, $R=\sqrt X$, $L=2^{\lfloor(\log_2 X)/4\rfloor}$ and $H=2^{\lfloor\log_2(\delta R)\rfloor}$. Here $\delta=1-\rho$ is the fixed [Jacobi deficit](../cassidy_tournament_20261229/ANGLE.md). Put
$$
 b_h(A;y)=2A(y)-A(y-h)-A(y+h),\qquad
 Z_h(y)=|b_h(A;y)|/X^{1/4}.
$$
Use dyadic $L\le h\le H$ and centers $y$ in $[X-8H,2X+8H]$ that are multiples of $h$. For **every** $A$ in the four rows of [the energy table](../cassidy_tournament_20261229/ENERGY.md), including $A_{\rm circ}=G+G(\cdot/3)$, and for the original circle, triangle-lattice and divisor counts separately,
$$
          \boxed{\displaystyle\sum_{h,y} Z_h(y)^p
               \ll_\epsilon X^{1/2+\epsilon}\qquad (2\le p\le6).}     \tag{1}
$$
In particular the fixed-allowance inequality for the positive parts holds unconditionally at $q=2,3$ as well as $q=1$, using $p=2q$. This does not reach $q=80$ or the unbounded subsequence required for Hardy.

For a single width $h$ the centers can be any $h$-separated integers in the stated range. For $V\ge1$ we obtain the stronger local count in any subinterval of length $Y$,
$$
 \boxed{\displaystyle
 \#\{y:Z_h(y)\ge V\}
 \ll_\epsilon X^\epsilon
 \left(\frac{X^{1/4}}{V^3}+\frac{Y}{R V^6}\right).}                  \tag{2}
$$
On the full domain it suffices to keep the second term with $Y\asymp X$. Constants can depend on all fixed lattice, dilation and cutoff data.

## A Gram estimate at each frequency scale

Write $e(u)=\exp(2\pi i u)$. Take $N\ge1$, $\beta$ a fixed nonzero real, and
$$
                   S(t)=\sum_{N<n\le2N} a_n e(\beta t\sqrt n),
        \qquad |a_n|\le n^{-3/4} .
$$
A subinterval of indices or a deleted set is allowed. At $c/\sqrt N$-separated real arguments in any interval of length $T$, for every $U>0$,
$$
         \#\{t:|S(t)|\ge U\}\ll_{c,\beta}
                      \sqrt N\,U^{-2}+T U^{-6}.                       \tag{3}
$$
A singleton band $n=1$ can be handled by the same argument with a smooth majorant around one.

Fix a real $W\in C^\infty_c((1/2,3))$ equal to one on $[1,2]$. The kernel for the Gram matrix is
$$
              K(z)=\sum_{n\ge1}|W(n/N)|^2 e(\beta z\sqrt n).
$$
For some small fixed $c_0>0$ depending on $\beta$,
$$
 |K(z)|\ll
 \begin{cases}
      N(1+|z|\sqrt N)^{-2}, & |z|\le c_0\sqrt N,\\
      N^{1/4}|z|^{1/2}, & |z|>c_0\sqrt N .
 \end{cases}                                                         \tag{4}
$$
Indeed periodization, or Poisson summation, gives
$$
        K(z)=N\sum_{\ell\in\mathbb Z}\int |W(u)|^2
                     e(\beta z\sqrt{Nu}-\ell Nu)\,du .
$$
The smooth compact support justifies evaluating the absolutely convergent Fourier series at zero. Put $F=|z|\sqrt N$. For $\ell\ne0$ with $|\ell|N>C_\beta F$ the derivative has magnitude $\gg|\ell|N$ and all higher derivatives are $O_\beta(F)$. Repeated integration by parts gives $O_{j,\beta}((|\ell|N)^{-j})$ per integral. For small $z$ this removes all nonzero frequencies, and the zero frequency has bound $O_j((1+F)^{-j})$ by the same argument or by absolute value. For large $z$ there are $O_\beta(F/N)$ remaining frequencies including zero. Each integral is $O_\beta(F^{-1/2})$. The derivative is monotone, with second derivative of magnitude comparable to $F$, so the part where the first derivative is at most $\sqrt F$ in magnitude has length $O_\beta(1/\sqrt F)$. On either remaining interval integrate once by parts, using monotonicity of the reciprocal derivative. This gives the second bound in (4).

On a subinterval of length at most $D$ suppose there are $m$ such large values. Align their phases, insert $W(n/N)$ on the exponential vectors and use Cauchy–Schwarz on the coefficients. Since $\sum |a_n|^2\ll N^{-1/2}$,
$$
 m^2U^2 \ll N^{-1/2}\sum_{j,k}|K(t_j-t_k)|
       \ll m\sqrt N+m^2 N^{-1/4}\sqrt D .
$$
The near part costs $O_c(N)$ per row by the spacing and (4). Choose $D=c_1\sqrt N\,U^4$ with $c_1$ small enough to absorb the last term. The resulting $m\ll\sqrt N/U^2$ over each of $O(1+T/D)$ subintervals proves (3).

## The frequency range depends on the height

Let $\tau>0$ be arbitrarily small, say $\tau<1/20$. For $V\ge1$ we only have to consider $V\ll X^{1/4}$, by the elementary $O(\sqrt X)$ discrepancy bounds and the bounded second difference of the main terms in [the mask calculation](../cassidy_tournament_20261229/MASK.md). Take
$$
                  M=\left\lfloor R X^\tau /V^2\right\rfloor .
$$
Then $X^\tau\ll M\le X^{1/2+\tau}$, even for $V$ near one. Uniformly at $x\asymp X$ including all shifted arguments, the discrepancy divided by $X^{1/4}$ can be approximated with error $o(V)$ by a fixed finite sum of real or imaginary parts of
$$
        (x/X)^{1/4}\sum_{n\le M} c_n n^{-3/4}e(\beta\sqrt{nx}),
                \qquad |c_n|\ll_\eta n^\eta\quad(\eta>0).             \tag{5}
$$
The coefficients for a fixed approximation are independent of $x$.

For the divisor count and disk use [Ivić and Sargos, (1.14) and (1.15), pp. 4–5](https://arxiv.org/pdf/math/0411537#page=4). Their remainders after normalization are $O_\eta(X^{1/4+\eta}M^{-1/2})=O_\eta(VX^{\eta-\tau/2})$. The respective $\beta$ are 2 and 1. A fixed dilation $x\mapsto x/d$ divides $\beta$ by $\sqrt d$ and rescales the fixed constants. Endpoint half-weights, if used, change a raw count by $O_\eta(X^\eta)$ by the divisor bound. We give the triangular-lattice justification below. All the [specified filtered counts](../cassidy_tournament_20261229/MASK.md) in (1) are finite linear combinations of these three types. No estimate here is asserted for an individual $R_{ab}$ with its additional indefinite norm term.

The normalized main term contributes $O(X^{-1/4})$ to the second difference. Remove from (5) the bands $N<n\le2N$ with dyadic $N<X^{-\tau}V^4$, handling $n=1$ as a band of scale 1. Their total contribution is $O_\eta(X^\eta X^{-\tau/4}V)=o(V)$ by absolute summation, with the convention that an empty range contributes zero. Thus for a large value some band with
$$
                X^{-\tau}V^4\le N\le R X^\tau/V^2                     \tag{6}
$$
must have second difference of size $\gg V/\log X$. In particular $V^6\le R X^{2\tau}$. In a last partial band, zero the unused coefficients. Dividing the coefficients by a uniform $O_\eta(X^\eta)$ factor, this gives for $F(x)=(x/X)^{1/4}S(\sqrt x)$ as in (3)
$$
              |b_h(F;y)|\ge U,\qquad U\gg_\eta V X^{-\eta}/\log X.    \tag{7}
$$
Choose $0<\eta<\tau/10$. The constants implicit in the reduction do not depend on $V$.

## Sampling at either side of the natural width

Fix this band, and put $s=R/\sqrt N$. We claim that the number in (7) in a center interval of length $Y$ is
$$
                    \ll \sqrt N\,U^{-2}+(Y/R)U^{-6}.                 \tag{8}
$$

* For $h\ge s$, one of the three values of $F$ has magnitude at least $U/4$. Split by that common choice of shift. Each shifted list has $h$-spacing, so its square roots have spacing $\gg1/\sqrt N$ and occupy an interval of length $O(Y/R)$. Apply (3).
* For $h<s$, put $g=s/h>1$. If $Y<h$ there is at most one center and it fits the first term whenever the event is possible, since $|S|\ll N^{1/4}$. Otherwise $Y\ge h$. There is a point $u\in[y-h,y+h]$ with $|F'(u)|\ge U/(2h)$ by integrating the derivative. Differentiation gives
  $$
       s|F'(u)|\ll |S(\sqrt u)|+|S_1(\sqrt u)| ,
  $$
  where $S_1$ uses the coefficients $a_n\sqrt{n/(2N)}$. Indeed the amplitude derivative costs $O(1/X)$ and a phase derivative costs $O_\beta(\sqrt N/R)$. At least one of the two sums therefore has magnitude $\gg Ug$. Sort the original centers and split by index modulo $\lceil4g\rceil$, and by the chosen sum. Within a list the selected $u$'s have spacing at least $4s-2h\ge2s$. Their square roots lie in an interval of length $O((Y+2h)/R)=O(Y/R)$. Applying (3) gives at most
  $$
       O\!\left(g\left(\sqrt N\,(Ug)^{-2}+(Y/R)(Ug)^{-6}\right)\right)
  $$
  across the lists. Both powers of $g$ save more than the cost of the split.

By (6), $\sqrt N\ll X^{1/4+\tau/2}/V$. Summing (8) over the $O(\log X)$ possible bands and fixed dilations proves (2) with an arbitrarily small loss since $\tau$ may be chosen as small as needed. For $Y\asymp X$, the ratio of the first term of (2) to the second is $V^3/X^{1/4}$, at most $X^\tau$ by (6). Sum the resulting full-range tail bound over dyadic $V\ge1$ to get (1) there. For $Z_h<1$ use $Z_h^p\le Z_h^2$ and [the unconditional grid second moment](../cassidy_tournament_20261229/ENERGY.md#proof-of-2-for-any-bounded-periodic-divisor-weight). The dyadic widths cost only a logarithm. All losses can be absorbed by starting with smaller exponents.

## The triangular lattice input to (5)

Here is a direct smoothing argument so the claim for the third count does not require a separate truncated summation theorem. Work at radius $r=\sqrt x$ in the lattice generated by $(1,0),(1/2,\sqrt3/2)$. Convolve the indicator of the disk with a nonnegative smooth radial bump of integral one supported at distance at most
$$
                         a=V X^{-1/4-\tau/4}
$$
from zero, obtained by scaling a fixed bump. The discrepancy changes by $O_\eta((1+Ra)X^\eta)$ before normalization, since only squared norms in an interval of length $O(Ra)$ are touched. Each integer norm has multiplicity $O_\eta(n^\eta)$ by the [Eisenstein divisor identity](../cassidy_tournament_20261229/MASK.md#why-the-three-signed-sums-count-these-regions) and the elementary divisor bound. Thus the normalized cost is $o(V)$.

Periodize the smooth convolution on the lattice. Its nonzero Fourier terms, up to the fixed inverse covolume, are
$$
          \frac{r}{|\xi|}J_1(2\pi r|\xi|)\,\widehat\phi(a\xi)
$$
at dual lattice points $\xi$, for the unscaled bump $\phi$. The disk transform follows by angular integration and radial antidifferentiation using [DLMF 10.9.1](https://dlmf.nist.gov/10.9#E1) and [10.6.6](https://dlmf.nist.gov/10.6#E6). The leading large-argument expansion [DLMF 10.17.3](https://dlmf.nist.gov/10.17#E3) has a cosine with phase $2\pi r|\xi|-3\pi/4$. After normalizing by $X^{1/4}$ the error is $O(R^{-1}|\xi|^{-5/2})$, summable. Dual lengths are $(2/\sqrt3)\sqrt n$ with the same multiplicity bound by inversion of the two-by-two Gram matrix. Grouping the radial coefficients gives (5) with $\beta=2/\sqrt3$. Repeated integration by parts gives the extra multiplier $O_j((1+a\sqrt n)^{-j})$. Since $a\sqrt M\gg X^{\tau/4}$, the tail beyond $M$ is negligible by choosing $j$ large in terms of $\tau$. The constant for a deleted origin is harmless.

## A limitation of using coefficient sizes alone

**PROVED for arbitrary band coefficients.** Set $X=2^{3m}$, $N=2^m$ and $h=N/2$. For $m$ large this is a tested width, with $y=X$ a tested center. Set $\beta=1$ and $a_n=n^{-3/4}e(-\sqrt{nX})$ for $N<n\le2N$. The real part of $F(X)$ aligns completely. At the neighboring centers the phase shift in cycles is
$$
         \sqrt n(\sqrt{X\pm h}-\sqrt X)
               =\pm\tfrac14\sqrt{n/N}+o(1)
$$
uniformly. Thus $b_h(\Re F;X)\gg N^{1/4}=X^{1/12}$. This already contributes $\gg X^{p/12}$ to a normalized $p$-th moment. At $p=6$ it exhausts the exponent $1/2$, and $p>6+12\delta$ would violate the fixed allowance for such bands.

One may even take $a_n=n^{-3/4}$ or zero with a fixed cosine phase. Allow the center to be one of $X+jh$ for $0\le j\le8$. For each $n$ the consecutive increments in cycles are in $[0.24,0.36]$ for large $m$. Hence this list crosses an interval of length $0.4$ centered on an integer, after incorporating the fixed phase, and includes a point in it. At some common center at least a ninth of the indices therefore have cosine at least $\cos(0.4\pi)>0$. Retain exactly these indices. The two neighboring phases differ from the central one by opposite shifts of size $\frac14\sqrt{n/N}+o(1)$, so each retained index contributes $\gg n^{-3/4}$ to the real second difference.

These examples vary the coefficient list. They satisfy the band size condition and the natural scale $N\asymp R/V^2\asymp V^4$ for $V\asymp X^{1/12}$. They do not have the prescribed divisor or norm coefficients. They leave open higher estimates that use their arithmetic structure.
