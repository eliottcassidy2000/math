# One gap test at each scale without a variable band cutoff

**PROVED reduction.** At order 160 one upper bound at each
$R=\lambda^k$ suffices, with no requirement for every upper
limit $N$ on the bands. The statistic uses fourteen positive
gap counts combined with fixed alternating weights. It is enough
to consider
$$
                         R^{-22}<|\Delta|<1/(4R).
$$
The [thin tent test](../05-knowledge/results/cassidy_near_zero_20261229/FOURTEEN.md)
has much narrower support and requires the extra upper limits.
Here a smooth autocorrelation allows rapid decay at large physical
heights and inversion using only **earlier** scales. The
one-sided bound itself remains **OPEN**.

## The measure and the bump

Use $p=160$, $q=p/2$, $\lambda=C$ from
[Cassidy's turn](torus-cassidy-constant.md), $\beta=2\delta$,
$0<\delta_0<\delta$. Use the
[band normalization](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md)
with radius $R$, $a_m=\phi(m/M)r_2(m)m^{-3/4}$, and
$S_M(t)=\sum_m a_m e(t\sqrt m)$, $e(t)=\exp(2\pi i t)$.
For each dyadic $M$ take the positive measure assigning mass
$\prod_{i=1}^p a_{m_i}$ to
$$
     \Delta=\sum_{i\le q}\sqrt{m_i}-\sum_{i>q}\sqrt{m_i}.
$$
Use ordered tuples satisfying [the prime restriction (1)](torus-hardy-prime-factors.md#the-restriction)
with all thresholds $M^{1/2-1/p}$, ignoring $2,3,5,7$ and all
primes through $\log(2M)$. Also require pairwise label distances
greater than $M^{1/2-1/p}$. Use these same choices at every scale.
Call the measure $\nu_M$ and let $B_M(t)=\int e(tu)d\nu_M(u)$.
It is real and even by interchange of the two halves. By the
[pure spectral deletion estimate](torus-hardy-prime-factors.md#the-order-160-improvement)
and Young's inequality, for every $\eta,\epsilon>0$,
$$
  \left|B_M(t)-|S_M(t)|^p\right|
     \le\eta|S_M(t)|^p+C_{\eta,\epsilon,p} M^{-1/2+\epsilon}
                  \qquad(t\in\mathbb R).                            \tag{1}
$$
There are no zero gaps because the square classes are independent.

A useful operation in [the flow argument of constantterm/gln](https://github.com/constantterm/gln/blob/main/GaussianModel/Foundations/Theta/WeilInequality.lean#L9-L45)
is to integrate two translated copies of a localized nonnegative
function. Here we use its elementary additive version only.
Choose a nonzero nonnegative smooth even bump $b$, nonincreasing
on $[0,\infty)$ and supported in $[-1/64,1/64]$. Use the
negative sign for the Fourier transform. Put
$$
 H=\frac{b*b}{\int b^2},\qquad
 \Psi=\widehat H=\frac{|\widehat b|^2}{\int b^2},\qquad
 h(u)=H(u/\lambda)-H(u).
$$
$H$ is nonincreasing on the positive axis by expanding $b$ into
its interval superlevel sets and using lengths of interval
intersections. Thus $h\ge0$, supported in $|u|\le\lambda/32$,
with $h(u)=O(u^2)$ at the origin by smooth evenness. In fact
$H''(0)=-\int(b')^2/\int b^2<0$. Also $\Psi$ is nonnegative
and Schwartz with a strictly positive lower bound for $|t|\le2$
by the cosine integral for $\widehat b$.

## The comparison

Write
$$
 P(z)=\prod_{j=0}^{12}(1-\lambda^{-(2j+1)}z)
                    =\sum_{i=0}^{13}(-1)^i b_i z^i,\qquad b_i>0,
 \qquad
 \mathcal M(R)=\{M\text{ dyadic}:
          R^{4\delta_0/(q-13)}< M < R^{1-2\delta_0/(q-3)}\}.
$$
At every $R=\lambda^k$, $k\ge0$ integer, use the counts
$$
      J_i(R,M)=\int_{R^{-22}<|u|<1/(4R)}
                          h(\lambda^{-i}Ru)\,d\nu_M(u).
$$
The full order-160 target $Y_p(X)\ll X^{1+\beta}$ for all
large radius scales $X$ is equivalent to
$$
  \boxed{\displaystyle
   \sum_{M\in\mathcal M(R)}\sqrt M
      \sum_{i=0}^{13}(-1)^{i+1}b_i J_i(R,M)
                               \ll R^\beta .}                       \tag{2}
$$
Here (2) requires only an **upper** bound, with no absolute
value. In particular the same $\mathcal M(R)$ is used in all
fourteen terms. The upper support bound follows from
$\lambda^{14}/32<1/4$ at the calibrated value. Removing
$|u|\le R^{-22}$ costs at most
$$
    O\left(R^{-42}\sum_{M\le R} M^{1/2+p/4}\right)=O(R^{-3/2})
$$
by the quadratic zero and $\sum a_m\ll M^{1/4}$, using dyadic
$M$. This deliberately coarse cutoff makes the test finite
without any estimate of the smallest nonzero radical sum.

## Why past scales suffice

Define
$$
 A(t)=\sum_{M\le |t|}\sqrt M\, |S_M(t)|^p,\qquad
 B(t)=\sum_{M\le |t|}\sqrt M\, B_M(t),\qquad
 F(R)=\frac1R\int_{\mathbb R}\Psi(t/R)B(t)\,dt .
$$
These vanish in the summands for $|t|<1$, and $A,B$ grow at
most as $(1+|t|)^{1/2+p/4}$ by the trivial coefficient bound.
Hence $F$ exists with no prior bound on any moment. It is
$O_L(R^L)$ at zero for every fixed $L$ by Schwartz decay.
By (1), $|B-A|\le\eta A+O_{\eta,\epsilon}(|t|^\epsilon)$
on $|t|\ge1$. The band target is equivalent to
$\int_X^{2X}A(t)\,dt\ll X^{1+\beta}$ by
[the short-radius comparison (5)](../05-knowledge/results/cassidy_near_zero_20261229/TENT.md#physical-normalization).
It is therefore equivalent to $F(\lambda^k)\le C_0\lambda^{k\beta}$
for $k\ge0$. In the forward direction sum the Schwartz majorant
on dyadic intervals to get an absolute bound. Conversely take
$X\le R<\lambda X$ on the progression and use $\Psi\ge c_0>0$
on $[1/\lambda,2]$ and $B\ge A/2-O(|t|^\epsilon)$, with
$\epsilon<\beta$.

Let $TF(R)=F(R/\lambda)$ and $D=(1-T)P(T)F$.
An upper bound $D(R)\le C_1R^\beta$ on the progression implies
the corresponding upper bound for $F$. Indeed every factor is
$1-aT$ with $0<a\le1$, and
$$
       (1-aT)^{-1}G(R)=\sum_{j\ge0}a^jG(R/\lambda^j)
$$
has positive coefficients and costs at most
$(1-a\lambda^{-\beta})^{-1}$ on this upper bound.
Extend to negative $k$ by rapid decay at zero. Telescoping
justifies each inverse since every intermediate finite difference
also decays rapidly at zero. No growth assumption at future
arguments enters this implication.

## Comparing the geometric difference to the finite statistic

Write $D(R)=R^{-1}\int K(t/R)B(t)\,dt$.
If $(1-z)P(z)=\sum d_i z^i$, then
$K(v)=\sum d_i\lambda^i\Psi(\lambda^i v)$. Its Fourier transform
is $\sum_{i=0}^{13}(-1)^{i+1} b_i h(\lambda^{-i}u)$.
The kernel is Schwartz and $K(v)=O(|v|^{26})$ at zero since
the Taylor coefficient of degree $2j$ acquires the multiplier
$(1-\lambda^{2j+1})P(\lambda^{2j+1})$. This is the
[thirteen-moment cancellation](../05-knowledge/results/cassidy_near_zero_20261229/FOURTEEN.md#exact-cancellation-at-the-origin)
with a different starting bump.

First discard bands outside $\mathcal M(R)$, while still
requiring $M\le |t|$. Choose $\delta_0<\delta_1<\delta$ and
then $\tau>0$ small enough that
$$
  (1-\tau)\delta_1>\delta_0,\qquad
  (1+\tau)(1-2\delta_1/(q-3))<1-2\delta_0/(q-3).
$$
For $|t|>R^{1+\tau}$ the entire cost is $O(R^{-1})$ by
Schwartz decay against the trivial polynomial bound, choosing
a sufficiently high fixed decay power. Throughout
$1\le|t|\le R^{1+\tau}$, omitted **large** bands are in the
unconditional high range at the comparable scale of $|t|$,
with fixed-factor slack. For omitted **small** bands this
argument works on $R^{1-\tau}\le|t|\le R^{1+\tau}$.
On $1\le|t|<R^{1-\tau}$ instead use the available total cost
for these small bands as follows. For every dyadic
$R^{9/10}\le X\le R$,
$$
   \sum_{M\le\min(2X,R^{4\delta_0/(q-13)})}
       \sqrt M\int_X^{2X}|S_M(t)|^p\,dt
                       \ll_\epsilon X^{1+\epsilon} R^{2\delta_0}.
                                                                    \tag{3}
$$

Indeed $4\delta_0/(q-13)<(9/10)/4096$ and the
[low-frequency estimate (6) and its consequence](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md#more-of-the-160th-moment-is-controlled)
bound each summand by $O_\epsilon(X^{1+\epsilon}M^{(q-13)/2})$.
Summing (3) with kernel size $O(1/R)$ costs $O(R^\beta)$.
On the last range $1\le|t|\le 2R^{9/10}$ use
$\sum_{M\le R^{4\delta_0/(q-13)}}\sqrt M |S_M(t)|^p\ll R^{0.01}$
by the trivial supremum, so no small-scale extension of (3) is
needed. On the high and comparable ranges use
[the endpoint bounds](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md#more-of-the-160th-moment-is-controlled)
at each dyadic scale $X\asymp|t|$. A possible extra band
$X<M\le2X$ is covered by the short-radius estimate (5) cited above.
Summing $O(X^{1+\beta})$ times the Schwartz majorant
$O_L(R^{-1}(1+X/R)^{-L})$ costs $O(R^\beta)$.
All estimates apply also to $B_M$ by (1), with the weighted
additive errors bounded by $O_\epsilon(|t|^\epsilon)$ after
reducing the losses.

Next restore $|t|<M$ for each retained $M$. On
$1/8\le |t|<M$ the same short-radius estimate costs
$O_\epsilon(R^{-1}\sum_{M\le R}M^{1+\epsilon})$.
On $|t|<1/8$ use the
[radial origin calculation (3)](../05-knowledge/results/cassidy_near_zero_20261229/FOURTEEN.md#exact-cancellation-at-the-origin),
$S_M(t)=M^{1/4}I(t\sqrt M)+O_L(M^{-L})$ with $I$ Schwartz.
Since $K$ vanishes to order at least 26, (1) bounds this cost by
$$
    \ll_\epsilon R^{-27}\sum_{M\le R}
                       (M^{27}+M^\epsilon)=O(1).
$$
All sums in $M$ are dyadic. Fourier transformation now shows that
$D(R)$ equals the left side of (2) up to $O(R^\beta)$. The
equivalence follows by the preceding positive inversion. This
argument never assumes the desired bound at a future scale.

## All higher orders and the remaining question

For every fixed $p=2q\ge160$ use
$m=\lceil(p/4-1)/3\rceil$ factors in $P$, with $j=0,\ldots,m-1$.
Use the same endpoint formulas with that $q$. The origin bound
per band is now
$O_\epsilon(R^{-1-2m}(M^{p/4-m}+M^\epsilon))$, so the same
summation works. The crude small-$t$ bound still uses
$(p/4+1/2)4\delta_0/(q-13)<0.01$.
In the counts take the range
$$
       R^{-(p/8+2)}< |u| < \lambda^{m+1}/(16R).
$$
Below this lower limit the cost is again $O(R^{-3/2})$.
This gives a version of (2) with $m+1$ counts and no auxiliary
upper limit at any such order. By the
[unbounded-order criterion](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#proof-at-all-orders-and-both-ends),
proving these inequalities at an unbounded sequence of fixed
orders would prove Hardy. No such uniform-in-scale arithmetic
inequality is established here.

The extra small gaps are consequential. A smooth compact
autocorrelation has a quadratic deficit at zero because
$\int(b')^2>0$. It cannot have a flat top there for a nonzero
compact smooth $b$. Thus dropping the near-zero part down to
a fixed multiple of $1/R$ would need a separate argument.
