# A common phase on disjoint prime supports

**PROVED reduction.** We strengthen the
[fixed coloring](torus-hardy-colors.md). One can choose that
coloring so that grouping its colors at each Cassidy scale forces
both of the following, simultaneously.

* At one point near the maximum of the rough squarefree sum, all
  the groups approximate the same **complex value** to relative
  error tending to zero.
* The product integral with a different group in each slot
  approximates the **untrimmed moment** of that sum, also with
  relative error tending to zero. The orders can grow. The
  approximation holds for every choice of the distinct groups.

The number of available groups is $(\log X)^{2-o(1)}$ and the
number of labels in each group on polynomial-sized bands is
at most $M^{1/2+o(1)}$. The weights are positive. Each group uses
only labels with all prime factors in that group. Groups are
merged differently as the cap increases. The assignment of each
prime to its original color is fixed. A
[coarser grouping](#a-second-grouping-for-pointwise-comparisons-everywhere)
also gives pointwise estimates throughout the cap.

**OPEN.** An upper bound for even one of the indicated products
at an unbounded sequence of orders would prove Hardy, with the
quantifiers below. The comparison does not give this upper bound.
In particular, a proposed argument from disjoint prime supports
to automatic cancellation must address the synchronized values.

## Definitions and statements

Use $S$, $V_d$, the region $\mathcal H_X$, and its measure
$d\mu=\sqrt M\,dt\,dM/M$ from the
[positive comparison](torus-hardy-positive.md#two-norms-and-a-common-dilation-estimate).
Thus $M\ge1/2$, $t\ge1$, $M\le t$ and $t\sqrt M\le X$.
All norms in this note use this entire cap. At $X=C^n$, put
$$
 u=1+\lfloor\log_2 n\rfloor,\quad b=\lfloor n/u\rfloor,\quad
 K=u^{10},\quad H=\lfloor b^2/K\rfloor,\quad r=2u .
$$
We work for sufficiently large $n$, in particular $b^4>L$ and
$H\ge r$. Here $L$ is the fixed lower cutoff in the coloring.
Write $f$ for $S$ restricted to squarefree labels whose primes
all split and exceed $b^4$. For $1\le a\le H$ use the colors
$(a-1)K+1,\ldots,aK$. Write
$$
 G_a(M,t)=\sum_{m}
      \phi(m/M)r_2(m)m^{-1/4}K^{-\omega(m)}e(t\sqrt m)
$$
over the labels of $f$ all of whose primes have one of those
colors. The unit is allowed in every group. At $M\ge2$ its
weight vanishes.

The coloring can be chosen to satisfy for every such $a$
$$
 \begin{aligned}
 \|G_a-f\|_p &\le u^{-2}\|f\|_p
                      &&(p=2,4,\ldots,r),\\
 |G_a(z_n)-f(z_n)|&\le u^{-2}\|f\|_\infty,
   & |f(z_n)|&\ge (1-1/u)\|f\|_\infty .                             \tag{1}
 \end{aligned}
$$
The point $z_n=(M_n,t_n)$ may be chosen using $f$ alone. Fix
one such point before inspecting the prime assignments.
It need not be a peak of each separate $G_a$.

For $p=2q\le r$ choose any distinct $a_1,\ldots,a_p$ from
$1,\ldots,H$. Define
$$
 I_p=\int_{\mathcal H_X}
       G_{a_1}\cdots G_{a_q}
       \overline{G_{a_{q+1}}\cdots G_{a_p}}\,d\mu.
$$
Expanding $G_a=f+(G_a-f)$ and applying Hölder to each term gives
$$
 \boxed{\quad
       |I_p-\|f\|_p^p|
       \le ((1+u^{-2})^p-1)\|f\|_p^p
       \ll u^{-1}\|f\|_p^p .
 \quad}                                                             \tag{2}
$$
In particular $\Re I_p$ is eventually positive. Its expansion
contains only tuples with squarefree total product, even for
growing $p$. On deleting $M<2$ the cost is $O_p(X)$ for fixed
$p$, since the unit is the sole possible nonzero label there.
Every remaining slot has private primes. No cancellation
estimate was used in this expansion.

**Hardy criterion.** For an unbounded sequence of fixed even $p$,
it suffices that at each sufficiently large $n$ there is one
choice of these distinct groups for which
$$
                     \Re I_p\ll_p X^{1+\beta},
               \qquad \beta=2(1-\rho).                              \tag{3}
$$
Hardy also implies (3) for every choice and every fixed even $p$.
Indeed the two-sided Euler comparison for $S,f$ in any of the
norms, including the supremum, costs at most
$$
             O_L(1)\exp\left(O_L\left(\sum_{j\le b^4}j^{-3/4}
                          \right)\right)
                 =\exp(O_L(b+1))=X^{o(1)} .
$$
This is the small-prime estimate of the
[coloring proof](torus-hardy-colors.md#a-uniform-comparison-in-expectation).
At each fixed $p$, (2) and (3) give $E_p(S,X)\ll_p X^2$ on all
large caps. Apply the [rectangle argument](torus-hardy-positive.md#why-the-cap-tests-hardy)
to prove sufficiency. Conversely Hardy gives $E_p(S,X)\ll_{p,\epsilon}
X^{1+\epsilon}$ for each $\epsilon>0$, which absorbs the cost.

There is a pointwise consequence at the same invariant $t\sqrt M$
as in [the two-sided peak sieve](../05-knowledge/results/cassidy_peaks_20261230/SINGLE.md).
If the disk sum on the cap reaches $X^\gamma$ for fixed
$\gamma>0$, then **all** the group sums have modulus at least
$X^{\gamma-o(1)}$ at the same $z_n$, with arguments differing by
$O(u^{-2})$. Indeed the supremum comparison gives this height
for $f$ up to subpowers and (1) transfers it. The point can move
from the original disk witness. The existence of any fixed
positive power attained on arbitrarily large caps is open.

## Forcing small errors on the same domain

Use the random colors of the [fixed construction](torus-hardy-colors.md#a-uniform-comparison-in-expectation)
as an auxiliary probability space. A prime $\ell>b^4$ admits all
the color indices through $HK\le b^2$. Its probability to be in
a specified group is
$$
                         q_\ell=K/\sqrt\ell .
$$
Thus $G_a$ is unbiased for $f$ and the centered expansion
[using forced prime divisors](torus-hardy-positive.md#centering-the-error-without-changing-the-positive-mean)
applies verbatim. Independence is required only between primes.

For $p$ in (1), put $B=\|f\|_p>0$ and $D_a=\|G_a-f\|_p$.
For the point test put $B=\|f\|_\infty$ and
$D_a=|G_a(z_n)-f(z_n)|$. We prove in both cases
$$
               \mathbb E (D_a/B)^r\le u^{-3r}\exp(O(1/u)).         \tag{4}
$$
Here and below use the bounds
$$
 c_\ell=\frac{2\ell^{-3/4}}{1-2\ell^{-3/4}},\quad
 \sum_{b^4<\ell\le 2X^{2/3}}\frac{c_\ell^2}{q_\ell}
      \ll\frac{\log\log X}{K}\ll u^{-9},\qquad
 \max_{\ell>b^4}\frac{c_\ell}{q_\ell}\ll\frac1{bK}.
$$
The sum uses eligible primes and the elementary prime harmonic
bound of the [one-set proof](torus-hardy-positive.md#one-random-set-for-every-order).

For the point test expand the centered difference as in that
proof. Each of its $r$ slots has a nonempty set of forced primes.
A prime used only once gives expectation zero. In every other
term the sum of the multiplicities is at least $r$, so inserting
$z=u^3$ for each occurrence pays for $z^{-r}$. Each forced
divisor contributes at most the product of the corresponding
$c_\ell$ times $B$, by contraction in the supremum norm. Thus
$$
 \mathbb E(D_a/B)^r
 \le z^{-r}\prod_{\ell}
   \left(1+2\sum_{j=2}^r {r\choose j}
        (z c_\ell)^j q_\ell^{1-j}\right)
 \le z^{-r}\exp\left(O\left(r^2z^2
                \sum_\ell c_\ell^2/q_\ell\right)\right).
$$
The product is over the same finite set and $rz c_\ell/q_\ell=o(1)$
uniformly. This proves (4) for the point.

For the integral norm we need the $r$th moment of an $L^p$ norm
even when $r>p$. Reveal the colors prime by prime. Let $g$ be
the current conditional mean of $G_a$. Initially $g=f$.
At prime $\ell$ write $Y=I_\ell/q_\ell-1$ using the indicator
of membership in group $a$. Then
$$
          g_{\rm next}=g+Y T_\ell g,\qquad
 T_\ell=2\ell^{-3/4} V_\ell(1+2\ell^{-3/4}V_\ell)^{-1},\qquad
                         \|T_\ell\|\le c_\ell .
$$
Indeed before the reveal the local factor is $1+2\ell^{-3/4}V_\ell$,
regardless of the earlier outcomes. Replacing it gives this formula.
The geometric inverse is valid by the cap contraction.

Take $\delta=u^{-3}$ and use the $L^p$ norm on two disjoint
copies of the cap. Follow the vector
$$
                 v=(g-f,\delta g),\qquad
                 w=(T_\ell g,\delta T_\ell g).
$$
The update is $v\mapsto v+Yw$ and
$\|w\|_p\le 2c_\ell\delta^{-1}\|v\|_p$. For $r\ge p\ge2$,
$$
 \frac{d^2}{ds^2}\|v+sw\|_p^r
    \le r(r-1)\|v+sw\|_p^{r-2}\|w\|_p^2
$$
on the required real segment. Indeed the first two derivatives
of $\int |v+sw|^p$ are bounded in absolute value by
$p\|v+sw\|_p^{p-1}\|w\|_p$ and
$p(p-1)\|v+sw\|_p^{p-2}\|w\|_p^2$ by Hölder. Apply the chain rule
to the $r/p$ power. The unit term keeps the norm positive.
Since $r c_\ell/(\delta q_\ell)=o(1)$ uniformly,
the intermediate norm to power $r-2$ costs at most twice
$\|v\|_p^{r-2}$ for large $n$. Taylor's formula, the zero
conditional mean of $Y$ and $\mathbb E Y^2\le1/q_\ell$ bound
the conditional mean of $\|v+Yw\|_p^r$ by
$$
               \|v\|_p^r\exp(O(r^2\delta^{-2}c_\ell^2/q_\ell)).
$$
Iterate from $\|v\|_p=\delta B$ to the final vector with first
component $G_a-f$. This proves (4) for the whole norm.

## One deterministic branch for every test

Augment the [conditional-mean construction](torus-hardy-colors.md#fixing-all-choices-by-finite-operations)
using the same probability law. For every $n$ with $C^n\ge4$,
$b^4>L$, $H\ge r$, and every group, include
$$
                  1+u^{3r}(D_a/B)^r
$$
for each integral test and the point test. Also include one
plus the count of eligible surviving labels in each dyadic
interval $[2^j,2^{j+1})$, $0\le j\le n+2$, per group.
These intervals suffice since $1<C<2$. One may use
$X=\max(4,C^n)$ and include small $n$ as well whenever the
integer conditions hold. For an effective point choice use
the explicit profile of that construction. On the compact cap
$\|f\|_\infty\ge4$ from $M=t=1$. Approximation on successive
finite grids with interval enclosures gives a point meeting
the strict version of the displayed near-maximum inequality.
For example parameterize the two intervals in the compact
integration formula there by $[0,1]^2$ and refine uniform grids.
The point can be fixed by a deterministic first successful
precision and grid order.

Use weights $(n+1)^{-8}$ for each new term. There are
$O((n+1)^3)$ such terms at $n$, so the expectation of the
normalized potential still has an effective summable tail.
The previous bound of 25 on prefix means becomes a larger
absolute constant. Each new quantity on the resulting branch
is at most a constant times $(n+1)^8$ times its expectation.
By (4) this gives
$$
     D_a/B\le u^{-3}\big(O((n+1)^8)\big)^{1/r}=O(u^{-3})
$$
uniformly because $r=2u$. This proves (1) for all sufficiently
large $n$. For the count, survival probability on an admissible
label is
$$
   K^{\omega(m)}m^{-1/2}\le m^{-1/2+\log K/(4\log b)}.
$$
Summing over a band and applying the same prefix bound gives
$O((n+1)^8 M^{1/2+\log K/(4\log b)})$, hence the asserted
exponent uniformly for $X^\eta\le M\le X^{2/3}$ with any
fixed $\eta>0$. No efficiency claim is made for the selection.

**Role of the scales.** The proof uses $t\sqrt M$ to contract
all forced divisors on the very same domain. The two paths
$V_{80}V_{2000}$ and $V_{20}^4$ are exactly the same operator
there. Counting them as independent would duplicate a term.
It is the independent prime choices followed by the norm
estimate (4) that produce genuinely disjoint sets.
The [finite replay](../04-computation/experiments/torus_hardy_positive.txt)
checks a small version of the prime update and the moment step.

## An unconditional bound on the cap

The exponent in this paragraph is for $t\sqrt M\le X$. This
region weights large $M$ differently from the
[original radius budget](torus-hardy-mirrors.md). For the
unmodified disk, every fixed real $p\ge2$ satisfies
$$
 \boxed{\quad E_p(S,X)\ll_{p,\epsilon}
          X^{1+(27/262)(p-262/27)_++\epsilon}. \quad}               \tag{5}
$$
In particular (3) holds for $p=2,4,6,8$, by (2) and the subpower
Euler cost. At $p=10$ the excess exponent from (5) is $4/131$,
above $\beta$. There is no transfer of the order $262/27$ to
the original radius budget here.

For fixed $M$, split time dyadically into $t\asymp T$ with
$M\ll T$ and $T\sqrt M\ll X$. Comparable endpoints cost bounded
factors. At heights $V\ge1$ the measure $\sqrt M\,dt$ of the set
where $|S_M|\ge V$ is
$$
   \ll_\epsilon X^\epsilon
        \left(\sqrt M V^{-2}+T M^{3/8}V^{-19/2}\right).             \tag{6}
$$
This is the [fixed derivative site count (4)](../05-knowledge/results/cassidy_six_20261229/ERROR.md#counting-the-high-values-before-integrating)
at $k=3$, followed by covering the set with intervals of length
$2/\sqrt M$. The parameters from [Heath-Brown, Theorem 3](https://arxiv.org/pdf/1601.04493#page=4)
are $a=1/10$, $b=4/15$ after the reciprocal Gram normalization,
giving $a/b=3/8$ and $2+2/b=19/2$. The proof uses only a
comparable frequency interval and coefficient envelope, so real
$M$ gives the same estimate. Bounded $M$ costs $O_p(X)$ directly.

Set $p_0=262/27$. On a nonempty level we have $V\ll M^{1/4}$
by the disk area bound and $V\ll_\epsilon T^{27/208+\epsilon}$
by [Huxley's estimate](https://doi.org/10.1112/S0024611503014485)
and the [smooth band recovery](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs).
Consequently $\sqrt M V^{p_0-2}\ll_\epsilon X^{1+\epsilon}$.
The other term in (6) has the useful extra factor
$$
 T M^{3/8}V^{-19/2}\ll X M^{-1/8}V^{-19/2}\ll X V^{-10}.
$$
Summing heights to order $p_0$ and using the ordinary second
moment below height one gives $O_\epsilon(X^{1+\epsilon})$.
The remaining integration $dM/M$ costs at most a logarithm.
For larger $p$, the two pointwise bounds imply
$V^{208/27+2}\ll_\epsilon X^{1+\epsilon}$ by multiplying the
constraints on $T$ and $\sqrt M$. This proves (5).

## A single growing order is enough

There is also an exact alternative to (3). At each sufficiently
large $n$, use just $p=r=2u$ and the **first** $r$ groups.
Hardy is equivalent to
$$
             \frac{\log(1+|I_r|)}{r\log X}\longrightarrow 0.        \tag{7}
$$
The preceding argument bounds the limsup by $27/262$, using
only the pointwise bound and $\mu(\mathcal H_X)\ll X\log X$.
The [angular resonance count](torus-hardy-angular-resonance.md)
lowers this to $297/2945$. The [two-factor criterion](torus-hardy-spectator.md)
keeps the same exponent using a positive matrix and the
complementary prime set.
For a direct proof of the equivalence, Hardy gives
$\|S\|_\infty=X^{o(1)}$, which implies (7) by (2), the supremum
Euler comparison and the volume bound. Conversely (7) and (2)
imply $\|f\|_r\le X^{o(1)}$. Euler inversion gives the same for
$\|S\|_r$, since its **norm** cost is independent of $r$.
For any large radius $R$ use the first cap $X=C^n\ge4R^{3/2}$.
On the [one-sided rectangle](torus-hardy-positive.md#why-the-cap-tests-hardy)
around a band value with $1\le M\le R$ and $R\le t\le2R$,
the value changes by $o(1)$ and the measure is $\gg R^{-4}$.
Thus
$$
      |S_M(t)|\le o(1)+O(1)R^{4/r}\|S\|_r=R^{o(1)}.
$$
Telescope the bands as in that proof. No assertion with a
constant depending on a fixed $p$ was applied to a growing $r$.
The missing step is lowering the limsup in (7) to zero.

## A second grouping for pointwise comparisons everywhere

The concurrent [aligned peak proof](../05-knowledge/results/cassidy_peaks_20261230/ALIGNED.md)
uses a local maximum over integer dilates and a Dirichlet series
to control support size. Combining those two ideas with (4)
gives a second grouping of the **same fixed coloring**. It
retains (1) and (2), still with squarefree total product, and
approximates the rough squarefree sum over the **whole cap**.

Replace $K$ by $K'=nK$, so $H'=\lfloor b^2/K'\rfloor
=(\log X)^{1-o(1)}$. For each coarser group form $G'_a$ by
the same formula with $K'$ and all the primes of its constituent
colors. This recomputes products across the merged colors.
Define
$$
 A(M,t)=\max_{d\ge1,\ d\text{ integer}} |f(M/d,\sqrt d\,t)|.
$$
Then on every sufficiently large cap and for every group,
$$
 \boxed{\quad |G'_a(M,t)-f(M,t)|\le u^{-2}A(M,t)+O(X^{-5}).\quad}    \tag{8}
$$
In particular this applies to every local dilation maximum,
even one chosen after seeing the coloring. The label count
remains at most $M^{1/2+o(1)}$ for $M\ge X^\eta$ at fixed
$\eta>0$.

Here are details for selecting the same branch. Include the
norm and selected-point tests of (4) for these groups too,
with the original $r$. The variance bound only decreases.
For a point anywhere in the cap the forced-divisor expansion
can use $A$ in place of the global supremum, since every shift
in the geometric inverse stays in the same finite family of
nonzero dilates. Use $s=2n$ slots and $z=u^3$. With the new
probabilities $q'_\ell=K'/\sqrt\ell$ we have
$$
 sz\max c_\ell/q'_\ell=o(1),\qquad
 s^2 z^2\sum c_\ell^2/q'_\ell\ll n/u^3.
$$
Thus by the point calculation the expectation of
$$
 \left(u^3\frac{|G'_a-f|}{A+X^{-6}}\right)^s
$$
is at most $\exp(O(n/u^3))$ at each point. Add to the list
one plus the **sum** of these quantities over a grid of
$O(X^{O(1)})$ points, one entry per group and cap.
Use a uniform grid in the unit square parameterizing the cap
with spacing at most $X^{-12}$, for instance using
$2^{12n}$ subdivisions per axis. The parameterization
is $O(X^2)$-Lipschitz since $M\ge1/2$. The sums, every fixed
integer dilate of $f$ and their maximum in modulus have
Lipschitz bounds $O(X^3)$ on the relevant rectangle. Indeed
$d m\le 2M$ in a nonzero dilated term, the additional time
frequency is $\sqrt{d m}$, and a width derivative costs
$O(1/M)$ on the support. Use $r_2(m)\ll_\epsilon m^\epsilon$
and the coefficient bound from the defining weights. Only
$d\le 2X^{2/3}$ need be included in the maximum. A dyadic grid
with $2^{12n}$ subdivisions has size $X^{O(1)}$ because $C>1$
is fixed. The prefix argument bounds the grid sum by its
expectation times $O((n+1)^8)$. Its $s$th root is $O(1)$,
giving $O(u^{-3})$ times the denominator on the grid.
Extension to the whole cap proves (8).

For the support add one plus the sum of $m^{-1/2}$ over
retained labels through $2^{n+2}$, one entry per group and cap.
For every fixed $\epsilon>0$ the expectation of this sum is
at most
$$
  2^{(n+2)\epsilon}\prod_{\ell>b^4}
          (1+K'\ell^{-1-\epsilon})
    \le 2^{(n+2)\epsilon}\exp(O_\epsilon(K'b^{-4\epsilon})).
$$
Here $K'b^{-4\epsilon}=o(n)$ for every such $\epsilon$.
Taking upper growth rates first and then $\epsilon\downarrow0$
gives $X^{o(1)}$, which is preserved by the polynomial prefix
loss. Multiplying by $\sqrt{2M}$ gives the claimed support
bound. All extra entries use the previous weights $(n+1)^{-8}$
and their number per cap remains polynomial of degree at most
three. This proves simultaneous selection. The smooth reference
in (8) has its small primes removed. The aligned peak proof
linked above also treats the full disk directly with integer
weights and potentially shared small prime factors.
