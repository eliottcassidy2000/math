# The all-positive assignment and one sparse set of primes

**PROVED reductions, with no trimming.** The all-positive assignment
in the [squarefree-product test](torus-hardy-coprime.md) can be
tested using only nonnegative coefficients on a random subset of the
split primes. Each prime is selected once for the entire experiment.
There are two versions.

* At the exact allowance $\beta=2(1-\rho)$ and order $p=160$, it
  suffices to bound a median of positive moments at each Cassidy
  scale. The support has at most $M^{1/2+(1+\beta)/160+o(1)}$
  labels in a band, almost surely. The comparison has no $R^\epsilon$
  loss in the allowance.
* In the coordinate $t\sqrt M$ a **single** selection with
  probability $1/\sqrt\ell$ for prime $\ell$ preserves the growth
  exponents of every fixed even moment almost surely. It uses at most
  $M^{1/2+o(1)}$ labels. Any fixed power beyond $1/2$ in the thinning
  probability already fails the second-moment budget for the same
  inverse weighting.

The [deterministic coloring](torus-hardy-colors.md) makes the
second construction effective and gives disjoint prime supports.

**OPEN.** The estimates compare the actual disk with these sparse
tests in both directions. The required cancellation among the
retained radicals remains to be proved. Independent fair signs have
zero mean on every nontrivial squarefree label. They cannot be
substituted for this experiment.

## The prime selection

Use real bands $M\ge1/2$ with the same smooth profile as in
[the disk expansion](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md).
Write
$$
 S_M(t)=\sum_m a_M(m)e(t\sqrt m),\qquad
 a_M(m)=\phi(m/M)r_2(m)m^{-3/4}.
$$
Set a band below $1/2$ to zero. Fix $L\ge 17$ (or the larger
cutoff of the squarefree-product test). Let $\mathcal D$ comprise
the squarefree integers supported on primes $\ell>L$ that are
$1\bmod4$, including 1. Write $f$ for $S$ restricted to $\mathcal D$.
For independently selected prime indicators $I_\ell$ with
$\Pr(I_\ell=1)=q_\ell>0$, put
$$
    G_M(t)=\sum_{m\in\mathcal D} a_M(m)e(t\sqrt m)
                            \prod_{\ell\mid m} I_\ell/q_\ell .
$$
These are shared indicators across all bands, times and powers.
The empty product equals 1. In particular $\mathbb E G=f$.
If the product of a tuple of labels is squarefree, its expected
weight is **exactly** the original weight, even with a prescribed
gap, sign split or ratio exclusion. The factors at a repeated
prime of multiplicity $j$ would instead contribute $q_\ell^{1-j}$.
The disjoint supports in the fourteen-count criterion are precisely
what makes it unbiased term by term.

When $q_\ell=\ell^{-\tau+o(1)}$ with $0<\tau<1$, each $m\in\mathcal D$
survives with probability $m^{-\tau+o(1)}$. For a uniform bound,
absorb the finitely many small primes in a constant and use the
power bound on every other factor. The expected number of survivors
in a dyadic band is at most $M^{1-\tau+o(1)}$. Markov's inequality
and summation over dyadic bands give this same upper exponent almost
surely. Adjacent dyadic bands cover arbitrary real bands.

## Two norms and a common dilation estimate

Let $p$ be a fixed even integer. In the first norm, $p\ge160$,
$R\ge1$ and the cap $N\ge1$ is finite. Write
$$
 \begin{aligned}
 J_{N,R}(g)&=R^{-1-\beta}\int_R^{2R}
          \int_{1/2}^{\min(N,t)}\sqrt M\,|g_M(t)|^p\,\frac{dM}M\,dt,\\
 \|g\|&=\sup_{R\ge1} J_{N,R}(g)^{1/p}.
 \end{aligned}                                                       \tag{1}
$$
Use all $R$ in the norm. One can test the estimate on just
$R=C^k$ for $k\ge0$ by covering comparable intervals, with
[Cassidy's $C$](torus-cassidy-constant.md). In the second norm
$p\ge2$, $X\ge4$, put
$$
 \begin{aligned}
 E_p(g,X)&=\iint_{\mathcal H_X}\sqrt M\,|g_M(t)|^p\,\frac{dM}M\,dt,
 &\|g\|&=E_p(g,X)^{1/p},\\
 \mathcal H_X&=\{t\ge1,\ 1/2\le M\le t,\ t\sqrt M\le X\}.
 \end{aligned}                                                       \tag{2}
$$
All these norms are finite at a fixed cap. In both cases
$V_dg(M,t)=g_{M/d}(\sqrt d\,t)$ satisfies
$$
         \|d^{-3/4} V_d g\|\le d^{-\sigma}\|g\|,\qquad
   \sigma=\begin{cases}3/4-(1+\beta)/(2p)&\text{in (1)},\\
                         3/4&\text{in (2)}.
           \end{cases}                                              \tag{3}
$$
Indeed the measure $\sqrt M\,dt\,dM/M$ and the coordinate
$t\sqrt M$ are unchanged. The band decreases, the time increases,
and $M/d\le\sqrt d\,t$. The only cost in (1) comes from changing
the radius normalizer from $R$ to $\sqrt d R$.

Consequently $\|S\|\asymp_L\|f\|$ in each norm. Apply the two
absolutely convergent [Euler expansions (5)](torus-hardy-coprime.md#removing-powers-and-shared-primes)
with (3). The large split-prime correction is $1-3z^2+2z^3$
and its inverse has no linear term either. The recursion
$V_{80}V_{2000}=V_{20}^{4}$ preserves this very same coordinate.
The inverse terms at $d=(80\cdot2000)^j$ have coefficient $4j+1$,
so their norm from $j\ge J$ costs at most
$O((J+1)160000^{-J\sigma})\|f\|$. The other primes require
the rest of the Euler product. The identity alone cannot center
a nonzero sum.

## Centering the error without changing the positive mean

For squarefree $D\in\mathcal D$, let $f[D]$ keep multiples of
$D$ in $f$. At each forced prime the ratio of its generating
series to the full squarefree factor is $2z/(1+2z)$. Expanding
and applying (3) gives
$$
   \|f[D]\|\le \|f\|\prod_{\ell\mid D} b_\ell,\qquad
       b_\ell=\frac{2\ell^{-\sigma}}{1-2\ell^{-\sigma}}.             \tag{4}
$$
This includes $D=1$. With $Y_\ell=I_\ell/q_\ell-1$ we have the
finite expansion on either capped region
$$
       G-f=\sum_{D>1,\ D\in\mathcal D}
                       f[D]\prod_{\ell\mid D}Y_\ell .
$$
An expected term in the even absolute power vanishes if a prime
appears in exactly one $D$. For $j\ge2$,
$\mathbb E|Y_\ell|^j\le2 q_\ell^{1-j}$, and it vanishes for
$q_\ell=1$. On each integration region separately use Hölder on
the $p$ slots, then (4). Writing $J$ for a single $J_{N,R}$ or
for $E_p(\cdot,X)$, we obtain
$$
 \boxed{\quad
 \mathbb E J(G-f)
 \le \|f\|^p\left[
    \prod_{\ell:\ q_\ell<1}
     \left(1+2\sum_{j=2}^p {p\choose j}b_\ell^j q_\ell^{1-j}\right)
                 -1\right].\quad}                                  \tag{5}
$$
The product uses only eligible primes through twice the band cap.
We enlarged the absolute sum by permitting some empty slots, while
excluding the completely empty choice. In (1) the supremum stays
**outside** expectation on the left. This distinction matters.

## A median at each radius is sufficient at the exact exponent

Take $\tau=2\sigma-1=1/2-(1+\beta)/p$ from (1) and
$$
                q_\ell=\min(1,K\log^2(2\ell)\ell^{-\tau}).
$$
Choose the fixed $K\ge1$ so the bracket in (5) is below $4^{-p}$.
This is possible uniformly in $N$. The term with $j=2$ is
$O_p(1/(\ell\log^2(2\ell)))$, and for $j>2$ the power in the
denominator is $j\sigma-(j-1)\tau=1+(j-2)(1-\sigma)>1$.
Every fixed factor becomes 1 as $K$ increases. Use dominated
convergence. The thinning power at 160 is about $0.493712$.

**Theorem.** For this law the all-positive order-$p$ moment
budget is equivalent to existence of a constant $A$ with
$$
             \Pr\{J_{\infty,C^k}(G)\le A^p\}\ge1/2
                         \qquad(k=0,1,2,\ldots).                    \tag{6}
$$
Here $J_{\infty,R}$ means just the upper band bound $M\le t$.
No probability of simultaneous success at all $k$ is assumed.

If the budget holds for $f$, Minkowski and (5) bound
$\mathbb E J_{\infty,R}(G)$ uniformly by taking $N\ge2R$
and Markov gives (6). Conversely fix $N$, let $B$ denote the norm
of $f$ from (1), and let $B_C$ be its restriction to the progression.
For $R\ge1$ choose $C^k\le R<C^{k+1}$. The two windows starting at
$C^k,C^{k+1}$ cover $[R,2R]$, and $B\le(1+C^{1+\beta})^{1/p}B_C
\le2B_C$. At each tested radius Markov applied to (5) gives
$J_{N,R}(G-f)^{1/p}\le B/2$ with probability at least $1-2^{-p}$
when $B>0$. This is enough with the sharper covering constant
$(1+C^{1+\beta})^{1/p}<3/2$. Intersect with (6) at that one
radius and use the triangle inequality. Thus
$B_C\le A+B/2$ and $B\le6A$. Let $N$ increase.
No large-time hypothesis was used to invert the argument.

To compare with the original **dyadic** budget, it suffices to
compare (1) without the cap for $S$ with
$\sum_{M\le R,\ M\ {\rm dyadic}}\sqrt M\int_R^{2R}|S_M|^p$.
Bands comparable to $R$ on either side cost $O_\epsilon(R^{1+\epsilon})$
by the [short-radius bound](../05-knowledge/results/cassidy_near_zero_20261229/TENT.md#physical-normalization)
and spacing for two factors. For output band $B<R/16$ insert
either $\sum_{M\ {\rm dyadic}}\phi(m/M)=1$ or
$\int_{1/2}^\infty\phi(m/M)\,dM/M=\log 2$ on integer labels,
dividing by $\log 2$ in the continuous case. Only $B/4<M<4B$
occurs. Recover the output weight by convolution with the
positive-frequency multiplier $\phi(\xi^2/B)$, zero on $\xi\le0$.
The kernel is bounded by $C_J\sqrt B(1+\sqrt B|v|)^{-J}$.
Restricting the inputs to $[R/2,4R]$ costs a negligible tail
by the trivial polynomial bound. Hölder and bounded overlap
in log scale prove both comparisons on a fixed number of
neighboring radius windows. The power allowance pays the
comparable bands. Thus (6) really does imply the
[original signed test](torus-hardy-autocorrelation.md#the-comparison)
at 160 by (3) and the corresponding two Euler inversions.

## One random set for every order

Now use (2) and the fixed law $q_\ell=\ell^{-1/2}$ at every
eligible prime. Thus $G$ keeps a squarefree label with probability
$1/\sqrt m$ and multiplies its weight by $\sqrt m$ when kept.
There is no signed multiplier.

**Theorem.** With probability one, for each fixed even $p\ge2$
there is a finite constant $A_p$ such that at all sufficiently
large $X=C^k$,
$$
 \boxed{\qquad
 (\log X)^{-A_p} E_p(S,X)
        \le E_p(G,X)\le(\log X)^{A_p} E_p(S,X).\qquad}               \tag{7}
$$
Consequently all upper growth exponents over real $X$ agree,
by monotonicity and the bounded scale ratio. The upper and lower
bounds in (7) are simultaneous along one selection of primes.

For the upper bound use (5). The exponent of a local term is
$3j/4-(j-1)/2=1/2+j/4$. Only $j=2$ is borderline. Since
$M\le X^{2/3}$, the product is at most a fixed power of $\log X$.
Indeed $\sum_{\ell\le Y}1/\ell\le e\log\zeta(1+1/\log Y)
=O(\log\log(3Y))$ by the Euler product and the integral bound on
zeta. Minkowski gives the same upper bound for
$\mathbb E E_p(G,X)/E_p(f,X)$ up to a constant.
Markov with two additional logarithmic powers and summation
over $X=C^k$ prove the upper assertion.

For the lower bound expectation alone is inadequate. Write
$Z=\log\|G\|$ in (2). This is finite, since the label 1 occurs
alone on a fixed open band just below 1 with nonzero weight.
If all choices other than $\ell$ are held fixed, write $G_0$
and $G_1$ for its two settings. We have the exact identity
$$
               G_1=G_0+2\ell^{-1/4}V_\ell G_0 .
$$
It uses squarefreeness and the factor 2 for each new split prime.
Since $V_\ell$ contracts in (2), the two possible values of
$Z$ differ by at most $c_\ell=C_L\ell^{-1/4}$, using
$2\ell^{-1/4}<1$ for the eligible primes. This is a
deterministic estimate holding for every setting of all other
primes, including the all-positive support.

Reveal the finitely many relevant indicators in increasing order.
Each successive change of the conditional expectation of $Z$
has the form $(I_\ell-q_\ell)d_\ell$, where $d_\ell$ is known
before the reveal and $|d_\ell|\le c_\ell$. For either sign, its
conditional exponential moment at argument $\pm1$ is bounded by
$\exp(C_L q_\ell c_\ell^2)$ by Taylor's inequality on a bounded
interval. Multiplying conditional bounds gives
$$
        \mathbb E\exp(\pm(Z-\mathbb E Z))
             \le \exp\left(C'_L\sum_{\ell\le2X^{2/3}}\ell^{-1}\right)
                    \le(\log X)^{C''_L}
$$
for all large $X$. Since
$\|f\|=\|\mathbb E G\|\le\mathbb E e^Z$, the positive sign gives
$\mathbb E Z\ge\log\|f\|-O_L(\log\log X)$.
The negative sign and Markov imply that
$Z\ge\log\|f\|-O_L(\log\log X)$ except with probability
$O((\log X)^{-2})$. Summability on the progression proves the
lower assertion after taking $p$th powers and restoring $S$
by (3). A countable intersection over the even orders completes
the proof.

## Why the cap tests Hardy

With $P(x)=\#\{(u,v)\in\mathbb Z^2:u^2+v^2\le x\}-\pi x$,
the following are equivalent for almost every selection above.

1. $P(x)\ll_\epsilon x^{1/4+\epsilon}$ for every $\epsilon>0$.
2. $E_p(G,X)\ll_{p,\epsilon} X^{1+\epsilon}$ for every fixed
   even $p\ge2$ and every $\epsilon>0$.
3. Along an unbounded sequence of fixed even $p$,
   $E_p(G,C^k)\ll_p (C^k)^{1+\beta}$ for every $k\ge0$ with
   $C^k\ge4$.

For the forward implication, use the
[disk recovery and frequency spacing](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs).
Hardy gives $|S_M(t)|\ll_\epsilon t^\epsilon$ for $t\ge M$
and $t\ge1$, uniformly in the same real smooth profiles.
For two factors the bound after integration to $T=X/\sqrt M$
is $O_\epsilon(T M^{-1/2+\epsilon})$ by the frequency spacing
and $T\ge M$. Insert $\sqrt M$ and integrate $dM/M$.
This costs $O_\epsilon(X^{1+\epsilon})$, and arbitrarily small
losses on the remaining factors prove the result for $S$.
Use (7). The second assertion immediately implies the third.

Conversely (7) yields $E_p(S,X)\ll_p X^2$ along those orders
and then at every real $X\ge4$. For dyadic $1\le M\le R$ and
$R\le t\le2R$, a rectangle
$M(1-R^{-2})\le M'\le M$, $t\le t'\le t+R^{-2}$
lies in $\mathcal H_{4R^{3/2}}$ for large $R$.
Differentiating the finite sum gives bounds $O(M^{1/4})$ in
$\log M$ and $O(M^{3/4})$ in time by the disk area estimate.
Thus the value changes by $o(1)$ on the rectangle, whose
measure in (2) is $\gg R^{-4}$. It follows that
$$
                         |S_M(t)|\ll_p 1+R^{7/p}.
$$
The [telescoping disk formula](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#proof-at-all-orders-and-both-ends)
and an arbitrarily large fixed available order prove Hardy.
This direction does not require uniform constants in $p$.

## Why taking still fewer primes fails for these weights

If $q_\ell=\ell^{-\tau}$ with $1/2<\tau<1$, the second-moment
conclusion in item 2 fails almost surely for $G$, unconditionally.
Fix $0<\nu<\min(1-\tau,\tau-1/2)$. Infinitely many dyadic
intervals $[Y,2Y]$ contain at least $Y^{1-\nu}$ eligible primes
by [divergence of their reciprocal sum](torus-hardy-euler.md).
Almost surely on all sufficiently late such intervals at least
$cY^{1-\nu-\tau}$ of these survive, by the variance bound for a
sum of independent indicators, Chebyshev and geometric summation.

Take $M$ from $[Y/2,4Y]$ and $t$ from $[5Y,6Y]$, inside
$\mathcal H_{12Y^{3/2}}$. The time integral of the squared sum
is bounded below by a constant times $Y$ times the sum of squared
coefficients. To see this insert a nonnegative smooth weight of
height at most one supported inside that interval, dilated from
a fixed nonzero bump. Off-diagonal absolute row sums divided by
$Y$ tend uniformly to zero by the spacing $\gg Y^{-1/2}$
and Fourier decay. The diagonal stays positive. Each retained
prime contributes squared coefficient $\gg Y^{2\tau-3/2}$
after integrating the squared profile over $dM/M$.
The resulting lower bound, including the measure factor, is
$$
                 E_2(G,12Y^{3/2})\gg Y^{1+\tau-\nu}.
$$
This exceeds $X^{1+\epsilon}$ for some fixed positive $\epsilon$.
At $\tau=1/2$ the same support argument gives at least
$Y^{1/2-o(1)}$ active labels along a sequence, matching the
upper exponent. The obstruction concerns this selection and
weighting scheme only.

## Where cancellation remains necessary

These transfers use cancellations of **centered selection errors**
and a deterministic comparison of the effect of one prime. A
proof of the remaining estimate must control the oscillation
$e(t\sqrt m)$ itself on the sparse support. It cannot discard
the mean. At the extreme $t=0$ even all-positive sparse
coefficients can add coherently, which is why the domain retains
$t\ge1$ and $M\le t$. The all-positive assertion is not an
almost-sure corollary of the earlier fair-sign calculation.

The [finite checks](../04-computation/experiments/torus_hardy_positive.txt)
test the identities including a shared-prime hostile case.
Run from the repository root.

~~~sh
python3 -B 04-computation/experiments/torus_hardy_positive.py | diff -u 04-computation/experiments/torus_hardy_positive.txt -
~~~
