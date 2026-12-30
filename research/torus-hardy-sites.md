# Using the distribution of differences in the site argument

**PROVED using the cited site argument.** For
$S(t)=\sum_{M/2\le n\le2M}a_n e(t\sqrt n)$ with $|a_n|\le M^{-3/4}$
and $M\ge2$, the number of $c/\sqrt M$-separated sites in an
interval of length $T$ with $|S(t)|\ge V\ge1$ satisfies
$$
 \boxed{\quad m\ll_{c,\epsilon} M^\epsilon
        \left(\sqrt M V^{-2}+T V^{-6.242}\right).\quad}              \tag{1}
$$
We use the [site differencing proof at $31/5$](../05-knowledge/results/cassidy_six_20261229/SITES.md)
from commit 264e15583b. Two changes save mass. First average the
first-derivative estimate over close pairs inside the parent.
Then use the last mirrored pair of bins either to cover the
central bin or to save one change of side.

For the actual disk the [signed autocorrelation test](torus-hardy-autocorrelation.md)
at $R=M^{41/40}$ now costs $O_\epsilon(M^{1.921975+\epsilon})$
on one band. The [previous site estimate](../05-knowledge/results/cassidy_six_20261229/BUDGET.md)
gave $1.9225$, and the [single derivative choice](torus-hardy-edges.md)
gave $1.9247984\ldots$. The target is $0.00627476\ldots$.
The large difference between these exponents remains **OPEN**.

## Setup and reciprocal estimates

Put $D=V^4$, $\sqrt M=D^a$ and $S_0=1.0605$. First take
$V\ge M^\eta$ for fixed small $\eta>0$ and $a\ge1.9$, so
$a\le1/(8\eta)$. On one interval of length $D^{a+S_0}$ suppose
there are more than $D^{a-1/2}$ sites. We use
[the regularization in section 3](../05-knowledge/results/cassidy_six_20261229/SITES.md#3-scales-and-regularization)
on the common refinement of all the scales below. The 625 rows
are fixed and the number of scales is bounded in terms of $\eta$.
One subset of $m'\gg_{c,\eta}m/(\log D)^{O_\eta(1)}$ sites suffices
for every row. Occupied parents at a level have equal branching
and their occupied children have equal populations. The mass of
a consecutive range of scales is the base-$D$ logarithm of the
number of occupied descendants per occupied parent. It is additive,
bounded by the log length plus $o(1)$, and totals at least
$a-1/2-o(1)$.

The [Gram and Poisson calculation](../05-knowledge/results/cassidy_six_20261229/SITES.md#1-the-local-inequality)
on this subset gives
$$
 (m')^2 D^{1/2}\ll_c m'D^a+(m')^2
             \left(D^{0.499}+\sum_L\sqrt L\,|U_L|\right),
 \qquad
 U_L=\mathbb E_{x,y,\ell}u_x\overline{u_y}\,
    G_\ell(x-y)e((x-y)^2/(4\ell)).
$$
Here $u_x$ aligns phases, $x,y$ are uniform retained sites and
$\ell$ is uniform in a dyadic interval $[L,2L)$ with
$D^{0.998}\ll L\ll D^{S_0}$. Negative differences give the conjugate.
The weights are supported at positive differences $\asymp D^aL$.
Their products of bounded order have uniformly bounded size and
total variation in $\ell$. The shorter sums of $\ell^{-1/2}$
cost $O(D^{0.499})$. It suffices to save a fixed power over
$D^{1/2}$ per block.

Use 625 rows
$$
 \gamma_-=i/10000,\quad \gamma_+=(i+1)/10000,\quad
 9980\le i<10605,\qquad D^{\gamma_-}\ll L\ll D^{\gamma_+}.
$$
Take $\alpha=\max(0.031,\gamma_+-1+0.00001)$ and let $B$ be
the midpoint of $1+2S_0+8\alpha$ and $5\gamma_- -28\alpha$.
The [rational checks](../04-computation/experiments/torus_hardy_coprime.txt)
give, throughout,
$$
 \begin{aligned}
 B/2-S_0-4\alpha-1/2&\ge0.00066,\\
 (5\gamma_--B)/14&>2\alpha,\qquad
 (B-2.25-S_0)/2>2\alpha,\\
 (4\gamma_--B+S_0)/14&>\alpha,\qquad \gamma_-/8>2\alpha .
 \end{aligned}                                                       \tag{2}
$$
For every interval $I\subset[L,2L)$ put $F=|A|/L$. We need
$$
 \frac1L\left|\sum_{\ell\in I}e(A/\ell)\right|\ll
 \begin{cases}
  1 & F\le1,\\
  F^{-1} & 1\le F\le D^{2\alpha},\\
  D^{-\alpha} & D^{2\alpha}\le F\ll D^{B-S_0},\\
  D^{-2\alpha} & D^{B-2.25-S_0}\ll F\ll D^{B-\gamma_-}.
 \end{cases}                                                         \tag{3}
$$
Where two ranges overlap use the stronger bound. For the second
line the phase increments $d_\ell=-A/(\ell(\ell+1))$ are monotone
of constant sign, with absolute values $\asymp F/L<1/2$ for large
$D$. Write each exponential as its forward difference times
$1/(e(d_\ell)-1)$. This factor has magnitude and total variation
$O(L/F)$ by integration of $O(|v|^{-2})$ on the increment
interval. Telescoping and partial summation prove the bound.

For the last two lines use the
[short reciprocal estimate](../05-knowledge/results/cassidy_six_20261229/SITES.md#2-a-short-reciprocal-estimate).
The bounds are $\sqrt F/L+1/\sqrt F$ through $L^{3/2}$, then
$F^{1/6}L^{-1/2}+F^{-1/6}$ through $L^{9/4}$, then
$F^{1/14}L^{-2/7}+F^{-1/14}L^{1/28}$. In the last range
the first term dominates and the upper endpoint is below $L^4$
with slack by (2). The middle range saves at least $L^{1/8}$.
All estimates permit bounded variation weights.

## One averaged estimate at the bottom

Use a single bottom region $[-a,B-S_0-a]$ in base-$D$ length
exponents. Suppose its mass is $\mu\ge\alpha$. Condition $x$
on its parent at the top of this region, and apply Cauchy–Schwarz
over that parent, $y$ and $\ell$ as in the
[first differencing step](../05-knowledge/results/cassidy_six_20261229/SITES.md#4-which-scales-suffice).
The upper bound for $|U_L|^2$ now uses two independent uniform
sites $x,x'$ in the same parent, with
$$
                       A=(x-x')(x+x'-2y)/4 .
$$
For the product of weights to contribute for any $\ell$,
both $x-y$ and $x'-y$ must be positive of size $\asymp D^a L$.
Thus $F\asymp D^a|x-x'|\ll D^{B-S_0}$. For fixed $x,y$ and
$Z\ge1$, spacing gives
$$
     \Pr(F\le Z,\ \text{weights can contribute}\mid x,y,
                      \text{parent})\ll_c Z D^{-\mu}.
$$
There are $O_c(Z)$ candidates for $x'$ and at least $D^\mu$ sites
in the parent. This includes the equal pair. Use (3) for each
pair **before** taking the absolute average over $x'$.
The part $F\le D^{2\alpha}$ costs
$$
    \ll D^{-\mu}+
     \sum_{\substack{Z\ {\rm dyadic}\\1\le Z\le D^{2\alpha}}}
                  Z^{-1}Z D^{-\mu}
       \ll D^{-\alpha}\log D .
$$
The rest costs $O(D^{-\alpha})$. This proves
$|U_L|\ll D^{-\alpha/2}\sqrt{\log D}$. Thus if this step is
unavailable the **entire** bottom region has mass less than
$\alpha$. Charging a unit cost on the whole small range instead
would lose $2\alpha$ of mass.

## The last pair in the reflected interval argument

Divide $[B-S_0-a,a+S_0]$ into $2r$ equal bins,
$r=\lceil(2a+2S_0-B)/1.5\rceil$, of width $h$. Then
$6\alpha<0.375<h\le0.75$ by the checks at $a=1.9$,
using $h\ge0.75(2a+2S_0-B)/(2a+2S_0-B+1.5)$.
Index them $0,\ldots,2r-1$. A heavy bin has mass at least $2\alpha$.
The [second differencing step](../05-knowledge/results/cassidy_six_20261229/SITES.md#4-which-scales-suffice)
works if a consecutive run of mass at least $\alpha$ has, for
every bin $i$ in it, a heavy partner $j$ with
$i+j\in\{2r-2,2r-3\}$. Indeed apply the first Cauchy–Schwarz
step over the run. With exception $O(D^{-\alpha})$ the difference
lies in some bin $i$ up to fixed factors. Now choose the partner
for $y,y'$ and apply Cauchy–Schwarz again conditional on $x,x'$.
The exception in the second square is $O(D^{-2\alpha})$.
The remaining numerator has magnitude $|(x-x')(y-y')|/2$,
bounded below by a constant times $D^{B-3h}$ and above by a
constant times $D^B$. This is the last range of (3). Taking the two
square roots in order proves $|U_L|\ll D^{-\alpha/2}$.

Suppose no such run exists. As in
[the mirrored pairing](../05-knowledge/results/cassidy_six_20261229/SITES.md#5-the-needed-scales-always-occur),
set aside the top bin $2r-1$ and the central bin $r-1$.
Pair $i$ with $2r-2-i$ for $0\le i<r-1$.
No pair can be heavy on both sides, and the central bin is
not heavy since it pairs with itself. Let $e$ pairs be empty,
meaning neither member is heavy. Between empty pairs the heavy
side can only change from upper to lower, since a lower heavy
followed by an upper heavy would give sum $2r-3$.
Thus there are at most $2e+2$ runs with constant heavy side.
The opposite members in each such run are consecutive, have
heavy partners and have combined mass below $\alpha$.

The central bin and all those opposite members together cost
at most $(2e+3)\alpha$. Here the status of the last pair,
$(r-2,r)$, matters.

* If its lower member is heavy, append the central bin to the
  opposite members of the last lower-heavy run. This is consecutive
  because it already contains $r$, and the appended bin has the
  heavy partner $r-2$ by the sum $2r-3$. There is no extra charge.
* If its upper member is heavy, the last block between empty
  pairs has only upper heavy members. There are at most $2e+1$
  constant-side runs. Add the central mass below $2\alpha$.
* If the pair is empty, there are at most $2e$ runs, again
  leaving room for the central mass.

The top, heavy and empty bins plus this estimate cost in total
$$
        h+(r-1-e)h+4e\alpha+(2e+3)\alpha+o(1)
                  \le rh+3\alpha+o(1).
$$
With the bottom region the total is at most
$a+S_0-B/2+4\alpha+o(1)\le a-1/2-0.00066+o(1)$.
This contradicts regularization. The strict margins absorb all
fixed scale factors and the logarithmic losses for fixed $\eta$.
Thus each $\sqrt L\,|U_L|\ll D^{0.499995}\sqrt{\log D}$,
giving $m'\ll D^{a-1/2}$ after absorption.

## Restoring the full range and the signed sum

Restoring logarithms and counting intervals of length
$D^{a+S_0}$ gives (1), since $2+4S_0=6.242$.
At $a<1.9$ the [fixed derivative calculation](../05-knowledge/results/cassidy_six_20261229/ERROR.md#counting-the-high-values-before-integrating)
with $k=5$ bounds the far Gram term on those same intervals
by $O_\tau(D^{a/28+S_0(57/140)+\tau})$, with
$1.9/28+S_0(57/140)<1/2$. For $V<M^\eta$ use the
[sixth-moment count](../05-knowledge/results/cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale)
and absorb $V^{0.242}$ by choosing $\eta$ sufficiently small.
The same argument allows $M^{o(1)}$ coefficient losses by
rescaling the height, using the sixth-moment count below 1.

With $Q=R/M$ and $p=2q\ge 8$ the
[height summation](../05-knowledge/results/cassidy_six_20261229/BUDGET.md)
now gives
$$
 \frac{\sqrt M}R\int_R^{2R}|S_M(t)|^p\,dt
 \ll_\epsilon R^\epsilon
             \big(Q^{q-3.121}+M^{-1/2}Q^{q-2}\big)                   \tag{4}
$$
for the actual disk. Indeed the physical bound limits the height
to $O_\epsilon(R^\epsilon\sqrt Q)$ and the two powers of height
in the sum are $p-6.242$ and $p-2$. The identical transfer in
[the signed endpoint proof](torus-hardy-edges.md#passing-to-the-actual-gap-counts)
applies for the smooth autocorrelation statistic and the common
smooth average of the tents at order 160. Thus the desired signed
bound holds for the original smooth test on any subset of
$$
                R^{1-\beta/76.88}\le M\le R,
$$
since $76.879<76.88$ and the second term has strict slack.
This is a convenient closed range. Any fixed denominator strictly
between $76.879$ and $76.88$ works too.

In [the squarefree reduction](torus-hardy-coprime.md) one may
accordingly lower the upper cutoff $b$ to $1-\beta/76.88$ at
order 160. The proof there only uses strict slack on the **full**
bands for a small enlargement, also for the same smooth profile
at real band sizes. The Gram estimate and physical supremum
are unchanged on these real scales. No bound for an isolated
unsmoothed squarefree tent follows by this operation.

## Untrimmed moments across all bands

There is also a conclusion with no excluded frequency interval.
For every fixed real $2\le p\le6.36$,
$$
   \sum_{M\le R}\sqrt M\int_R^{2R}|S_M(t)|^p\,dt
   \ll_{p,\epsilon}R^{1+(50/909)\max(0,p-6.242)+\epsilon}.             \tag{5}
$$
The sum is over dyadic bands of the actual disk. In particular
the $R^{1+\beta}$ target holds for
$p<6.242+(909/50)\beta=6.35329288\ldots$ in this range.
This controls every observation time in the integral, with no
common exceptional set deleted.

Indeed combine (1) with the
[reciprocal estimate at $k=6$](../05-knowledge/results/cassidy_six_20261229/BUDGET.md#the-moment-measured-on-a-full-turn).
For $V\ge1$ at any nonempty height level one has
$M\ll_\epsilon R^{1+\epsilon}/V^2$ by the physical upper bound.
Thus after dividing the site count by $R$ the two available
estimates give
$$
 \ll_\epsilon R^\epsilon\left(
     R^{-1/2}V^{-3}
      +\min\{V^{-6.242},R^{3/130}V^{-433/65}\}\right).
$$
For the first term use $V\ll_\epsilon R^{27/208+\epsilon}$
from [the disk discrepancy estimate used in the grid proof](../05-knowledge/results/cassidy_concentration_20261229/TURN.md#why-the-allowance-is-enough)
and [the smooth band recovery (3)](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs).
In detail the convolution has bounded kernel norm on comparable
radii, and rapid decay absorbs the elementary polynomial growth
away from them and the integrable origin. This gives a bounded
first term after multiplication by $V^p$ since
$(6.36-3)27/208<1/2$. For the minimum the powers cross at
$V=R^{50/909}$. The exponent above the crossing is decreasing
after multiplication by $V^p$. The maximum is therefore at
height 1 or at the crossing. Covering by intervals of length
$2/\sqrt M$, using the ordinary second moment below height 1
and summing dyadic bands and heights proves (5).

**Checks.** The [replay](../04-computation/experiments/torus_hardy_coprime.py)
checks all 625 derivative and mass margins with rational arithmetic
and tests the run bound on small abstract bin sequences. It does
not check the analytic inequalities by sampling. The remaining
middle needs a further bound on the heights themselves or another
source of cancellation in their contribution.
