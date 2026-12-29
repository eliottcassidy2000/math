# High moments on shared returns and their dilates

**PROVED with cited inputs.** A power-sized peak in the disk error
cannot hide in one angular cell. Even the *untrimmed* high-moment
mass, normalized to total mass one, becomes uniform in the two
angles on their closed orbit. We can evaluate growing moments
after removing a common small exceptional set at logarithmically
many recursive depths. Below a fixed threshold we can remove the
exception set from the proof entirely.

**OPEN.** The size of the untrimmed high moments remains unknown
at general orders. The last section gives the exact estimate still
needed for Hardy. Here Hardy means the circle bound for squared
radius $x$, namely $P(x)=O_\epsilon(x^{1/4+\epsilon})$ for all
$\epsilon>0$. There is no claim about an optimal range or priority.

The [adaptive depth theorem](torus-hardy-exceptions.md) keeps every
power-sized peak within a subpower additive error and gives a
counting criterion on the rare roots. For sums across depths, the [400-fold phase map](torus-hardy-chain.md)
gives a Gaussian limit. One can even [condition on both tests at
every depth](torus-hardy-shared-chain.md) along sublogarithmic chains.

## Setup and main estimates

Use the [disk filter and acceptance rules](torus-hardy-grid.md).
For positive integers $J$, write
$$
 \begin{aligned}
 &\delta=1-\rho,\quad x_j=(\delta j)^{4/3},\quad
 X=x_J,\quad R=\sqrt X,\quad I=\{J+1,\ldots,2J\},\\
 &P(x)=\#\{(m,n)\in\mathbb Z^2:m^2+n^2\le x\}-\pi x,\\
 &LF(x)=F(x)-F(80x)/80-F(2000x)/2000+F(160000x)/160000,\\
 &Y_j=x_j^{-1/4}LP(x_j),\qquad
 \omega=(1/C,1/C_+),\qquad G=\overline{\mathbb Z\omega}
       \subseteq(\mathbb R/\mathbb Z)^2.
 \end{aligned}
$$
$C$ is [Cassidy's constant](torus-cassidy-constant.md#the-named-constant)
and $80C_+$ the variance turn. A shared return means
$1-\cos(2\pi j\omega_i)\le\delta$ for both coordinates. More
generally let $A$ be any **fixed** positive Haar measure subset
of $G$ with Haar-null boundary and put $I_A=\{j\in I:j\omega\in A\}$.
For averages use $\mathbb E_I,\mathbb E_{I_A}$, with the indicated
set's own cardinality as denominator. Shared returns satisfy these
hypotheses by the [two-turn calculation](torus-hardy-grid.md#a-thinner-test-using-both-turns).
No independence assumption on the two turns is required.

Write $S$ for the random circle series defined below.
Natural logarithms are used unless a base is indicated.

1. **All indices retained.** For **any** real order
   $2\le p=p(J)\le 10^{-3}\log\log R$,
   $$
   \boxed{\displaystyle
   \frac{\mathbb E_{I_A}|Y_j|^p}{\mathbb E_I|Y_j|^p}\longrightarrow1.}       \tag{1}
   $$
   There is no assumption of a bounded denominator. For each fixed
   $0<p<262/27$ the two averages themselves converge to
   $\mathbb E|S|^p$. The latter conclusion extends to $0<p<836/83$
   **conditionally** on the pointwise estimate in the
   [Cen–Gao–Zhang–Zhang preprint](https://arxiv.org/abs/2610.21730).

2. **One exceptional set for a whole chain.** Fix $0<\sigma<1/5$,
   and allow all integers $s\ge0$ with $400^s\le R^\sigma$.
   There is a single $B_J\subset I$ with
   $$
        |B_J|\ll_\sigma J\exp(-\tfrac14\sqrt{\log R})
   $$
   such that uniformly over these $s$ and all even
   $2\le p\le\tfrac15\log_2\log R$,
   $$
     \boxed{\displaystyle
       \mathbb E_{I_A}\left[\mathbf1_{j\notin B_J}
                          |Y_{8000^s j}|^p\right]
                     =(1+o(1))\,\mathbb E|S|^p.}                        \tag{2}
   $$
   Moreover $\|S\|_p=p^{1/4+o(1)}$ as $p\to\infty$. In particular
   for every $a>0$ and $K>0$, **without any deletion**,
   $$
     \frac{\#\{j\in I_A:\max_s |Y_{8000^s j}|>
                       (\log\log R)^{1/4+a}\}}{|I_A|}
                      \ll_{a,K,\sigma,A}(\log R)^{-K}.                   \tag{3}
   $$
   Selection in (2)–(3) is at the root. All descendants are
   tested, including any which are themselves shared returns.
   No return property is propagated by multiplication.

3. **Where a proof would have to improve (2).** If Hardy fails,
   some blocks have a power-sized maximum. In those blocks (2)
   at depth zero misses essentially **all** the mass at growing
   even orders common to (1) and (2). That missing mass itself
   visits every such angular cell in its Haar proportion.

The starting mechanism is the [discrete second moment](torus-hardy-grid.md#frequencies-and-the-discrete-off-diagonal).
The obstruction to expanding everything absolutely is
[crowding of tuple sums](../05-knowledge/results/gauss_circle_odd_star_20261207/RESONANCE.md).
The extra information used here is the small change of the physical
count at adjacent indices. The [aligned shell moments](../05-knowledge/results/cassidy_concentration_20261229/TURN.md)
sum over a different set of centers and widths. Their exponent
allowance cannot simply be assigned to this grid.

## Reading all depths from the root

The identity $80\cdot2000=20^4$ acts by **three different powers**
$$
   j\mapsto20^3j,\qquad \sqrt{x_j}\mapsto20^2\sqrt{x_j},
   \qquad x_j\mapsto20^4x_j.
$$
Put $D=400^s$, $R_s=DR$ and
$b(n)=r_2(n)-r_2(n/80)-r_2(n/2000)+r_2(n/160000)$, with
$r_2$ zero on nonintegers. For a cutoff $M$ set
$$
 S_{s,M}(j)=\frac1\pi\sum_{n\le M}b(n)n^{-3/4}
       \cos(2\pi D\sqrt{nx_j}-3\pi/4).
$$
Choose $0<\xi<1$ so that
$(1+\sigma)(5/4+3\xi/4)<3/2$. This is precisely where the
restriction $\sigma<1/5$ enters. With $N=\lfloor R_s^{1+\xi}\rfloor$
and $1\le M\le N$ we have for a constant $c_\sigma>0$
$$
  \mathbb E_I|Y_{8000^s j}-S_{s,M}(j)|^2
      \ll_{\sigma,\epsilon} M^{-1/2+\epsilon}+R^{-c_\sigma}.            \tag{4}
$$

Indeed the [truncated formula of Popov, (1.5)–(1.8)](https://doi.org/10.1070/IM8341)
applied at $q x_{8000^sj}$ with cutoff $\lfloor N/q\rfloor$
gives squared remainder $O_\epsilon(R_s^{-\xi+\epsilon})$
after normalization. For $0<|h|\le4\sqrt N$ the second derivative
estimate on the **original** $J$ indices is, for any real $v$,
$$
  \left|\mathbb E_I e^{2\pi i(hD\sqrt{x_j}+vj)}\right|
       \ll \frac{\sqrt{R_s|h|}}J+(R_s|h|)^{-1/2}.                      \tag{5}
$$
The derivative of order two has magnitude $\asymp |h|R_s/J^2$.
This is the same calculation as in the grid proof, including its
uniformity under addition of a linear phase.

Expand the squared tail from $M$ to $N$. The zero frequencies cost
$O_\epsilon(M^{-1/2+\epsilon})$. The other terms in (5) cost at most
$$
 \ll_\epsilon \frac{\sqrt{R_s}}{J}N^{3/4+\epsilon}
                  +R_s^{-1/2}N^{1/4+\epsilon}.
$$
For the second sum use $|\sqrt m-\sqrt n|^{-1/2}\ll
m^{1/4}(m-n)^{-1/2}$ for $m>n$ and sum first over $n$. Both terms
have a power saving since $J=R^{3/2}/\delta$ and $\xi$ was chosen
with slack. This proves (4), taking smaller losses if necessary.
When $s=0$ alone we can take $\xi=1/5$ and the last term in (4)
can be taken as $O_\epsilon(R^{-1/10+\epsilon})$. The mean-square
estimates also hold with any fixed bounded translation of $I$.

## Why angular selection preserves even a divergent moment

At $s=0$ take $M=\lfloor R^{1/5}\rfloor$. The phase increment
at index $n$ is $O(R^{-1/2}\sqrt n)$, so the low-frequency sum
changes by $O(R^{-1/2}M^{3/4})$, by summing $r_2$ using disk area.
By (4) on the two neighboring blocks,
$$
        \mathbb E_I|Y_{j+1}-Y_j|^2\ll R^{-1/12}.                       \tag{6}
$$
There is also a uniform elementary bound
$$
        \max_{j\in I}|Y_{j+1}-Y_j|
                  \le \exp(10\log R/\log\log R)                       \tag{7}
$$
for all sufficiently large $R$. Indeed $q(x_{j+1}-x_j)=O_q(\sqrt R)$,
so each disk adds at most $O_q(\sqrt R)$ shells. For $n\ll R^2$,
$r_2(n)\le4\tau(n)$. The primes below $\sqrt{\log R}$ contribute
$O(\sqrt{\log R}\log\log R)$ to $\log\tau(n)$, and the sum of the
exponents at the larger primes is at most $2\log n/\log\log R$.
Use $a+1\le2^a$. Normalization divides by $\asymp\sqrt R$, and
the change of normalization alone costs $O(1)$ even using the
area bound for $N$.

For $p$ in (1), (6)–(7) give
$\mathbb E_I|Y_{j+1}-Y_j|^p\ll R^{-1/15}$. The full-grid norm
$\|Y\|_{p,I}$ is bounded below by a fixed positive constant by
the [second moment](torus-hardy-grid.md#joint-law-on-the-accepted-indices).
Set $a_j=|Y_j|^p/\sum_{i\in I}|Y_i|^p$. The mean value inequality
and Hölder on the internal edges give
$$
    \sum_{j=J+1}^{2J-1}|a_{j+1}-a_j|
        \le 2p\,\frac{\|Y_{j+1}-Y_j\|_{p,I}}{\|Y\|_{p,I}}
        \ll p R^{-1/(15p)}=o(1).
$$
The largest $a_j$ is at most $1/J$ plus this variation, so both
endpoint weights vanish as well. Summation by parts now gives
$\sum_{j\in I} a_j e^{2\pi i j v}=o(1)$ for every fixed
$v\notin\mathbb Z$, since the unweighted partial sums are bounded.
For integer $v$ the sum is one. Apply this to the characters of
$G$, then approximate the indicator of $A$ from above and below
by trigonometric polynomials in Haar integral. The weighted and
ordinary proportions both tend to the same positive Haar measure.
This proves (1).

There is a stronger version on blocks containing a peak. Suppose
$\max_I |Y_j|\ge R^\eta$ for some fixed $\eta>0$ along a sequence.
Then for **any** $p\to\infty$ with $p\le R^{\eta/2}$ we have
$\|Y\|_{p,I}\ge R^\eta J^{-1/p}=R^{\eta-o(1)}$.
Bound (7) alone now gives variation $O(R^{-\eta/2+o(1)})$.
Thus (1) persists even up to those orders on that sequence.

## The comparison series

Let $U_d$ be independent uniform points of $\mathbb R/\mathbb Z$,
indexed by positive squarefree integers $d$. Define
$$
 S_M^*=\frac1\pi\sum_{d l^2\le M}
       \frac{b(d l^2)}{(d l^2)^{3/4}}
             \cos(2\pi l U_d-3\pi/4),\qquad S=\lim_{M\to\infty} S_M^* .
$$
Here and below the sum uses squarefree $d$ and $l\ge1$. Each
centered $d$-block has sup norm $O_\epsilon(d^{-3/4+\epsilon})$.
For independent centered variables bounded by $B_d$ in absolute
value, the $p$-norm of the sum is $O(\sqrt{p\sum B_d^2})$ for
$p\ge2$. Indeed convexity bounds each exponential moment by
$\cosh(t B_d)\le\exp(t^2B_d^2/2)$, then optimize the exponential
tail bound and integrate. For $d\le M$ the part with $dl^2>M$
is $O_\epsilon(M^{-1/4+\epsilon}d^{-1/2})$ by summing over $l$.
This gives convergence in every finite $L^p$ and
$$
 \|S-S_M^*\|_p\ll_\epsilon\sqrt p\, M^{-1/4+\epsilon},
 \qquad \|S_M^*\|_p+\|S\|_p\ll_\epsilon p^{1/4+\epsilon}.               \tag{8}
$$
For the second estimate sum $d\le p$ by absolute values and
the rest by the independent bound. The first harmonic at $d=1$
gives a fixed positive lower bound in $L^2$ for every $M\ge1$.

For a matching exponent, there are $p^{1-o(1)}$ odd squarefree
$d\le p$ with $r_2(d)>0$. Indeed there are $\gg p$ pairs of
opposite parity in the disk, so $\gg_\epsilon p^{1-\epsilon}$
distinct odd norms by the divisor bound. Those with
$d\le p^{1-4\epsilon}$ account for at most
$\sum_{d\le p^{1-4\epsilon}}\sqrt{p/d}\ll p^{1-2\epsilon}$
integers. For the rest $l\le p^{2\epsilon}$, and representability
of $d l^2$ implies that of $d$ by the two-square criterion.
For this collection of $d$ use the probability density
$$
          W=\prod_d(1+\cos(2\pi U_d-3\pi/4)).
$$
It has mean one and is at most $2^p$, hence
$\|W\|_{p/(p-1)}\le2$. Only the first harmonic in each selected
block contributes to $\mathbb E[WS]$. As $b(d)=r_2(d)$ there,
$$
        2\|S\|_p\ge\mathbb E[WS]
          =\frac1{2\pi}\sum_d r_2(d)d^{-3/4}
          \ge p^{1/4-o(1)} .
$$
This proves the asserted growth. The product only tilts finitely
many variables, so passage to the limit is justified by (8).

## Growing orders with one common deletion

Set $M=\lfloor\exp(\sqrt{\log R})\rfloor$ and let $m$ be even,
$2\le m\le(2/5)\log_2\log R$. Then for every real $v$,
$$
 \mathbb E_I e^{2\pi i v j} S_{s,M}(j)^m
   =\big(\mathbb E_I e^{2\pi i v j}\big)\mathbb E(S_M^*)^m
                      +O_\sigma(R^{-1/2+o(1)}).                       \tag{9}
$$
In the expansion the sum of absolute coefficients is
$\le (C_0 M^{1/4})^m=R^{o(1)}$. The frequencies before scaling by
$D$ are $h=\sum_{i=1}^m\pm\sqrt{n_i}$. Those with $h=0$ are
exactly the terms surviving the independent phase average, by
rational independence of distinct squarefree radicals. If $h\ne0$,
it is an algebraic integer of degree at most $2^m$. All conjugates
have size at most $m\sqrt M$. Its nonzero integer norm gives
$$
       |h|\ge(m\sqrt M)^{-(2^m-1)}=R^{-o(1)}
$$
since $2^m\log(m\sqrt M)=O((\log R)^{9/10})$.
Now (5) gives (9), including for the largest permitted $D$.
This calculation is made **before** taking absolute values in
the high-frequency remainder of the physical count.

In (9) take $m=p$ and sandwich $\mathbf1_A$ between fixed
trigonometric polynomials on $G$ whose integrals differ by
arbitrarily little. The integrand $S_{s,M}^p$ is nonnegative.
The main term is bounded below by $c_0^p=R^{-o(1)}$ for some
$c_0>0$, by the first harmonic. Thus
$\mathbb E_{I_A}|S_{s,M}|^p=(1+o(1))\mathbb E|S_M^*|^p$.
The use of fixed polynomials before sending their integral gap
to zero needs no quantitative Diophantine assumption on $C,C_+$.
By (8) the replacement of $S_M^*$ by $S$ costs relative $o(1)$
even after raising the norms to power $p$.

Define $B_J$ by the existence of an allowed $s$ with
$$
        |Y_{8000^s j}-S_{s,M}(j)|>M^{-1/16}.
$$
Markov applied to (4), followed by a union bound over
$O_\sigma(\log R)$ depths, gives
$|B_J|/J\ll_{\sigma,\epsilon}(\log R) M^{-3/8+\epsilon}$,
which implies the stated bound. On $B_J$ the contribution of
$|S_{s,M}|^p$ in the root average is at most
$$
     (|B_J|/J)^{1/2}\left(\mathbb E_I|S_{s,M}|^{2p}\right)^{1/2}
        \le (|B_J|/J)^{1/2}\exp(O(p\log(2p)))
$$
by (8)–(9). This is negligible even relative to $c_0^p$.
Outside $B_J$ the $L^p$ norm changes by at most $M^{-1/16}$
when we substitute the physical values. Since $pM^{-1/16}=o(1)$,
this proves (2). To deduce (3) use the largest allowed even $p$
and (8) with $\epsilon<a/2$. The bound per depth outside $B_J$
is $\exp(-\Omega_a(\log\log R\,\log\log\log R))$. This absorbs
the number of depths and every fixed power of $\log R$.

## Untrimmed convergence below the peak threshold

Write $p_0=262/27$, or conditionally $836/83$. By the
[large-value estimate, (5)](torus-hardy-peaks.md#moment-range-and-the-remaining-obstruction),
$\|Y\|_{p_0,I}\ll_\epsilon R^\epsilon$.
For this argument choose a **different** cutoff
$M=\lfloor R^{1/100000}\rfloor$ at depth zero. The proof of (9)
for the fixed order $m=12$ still saves a power. Indeed
$(2^{12}-1)/200000<0.021$, and the sum of absolute coefficients
is $O(R^{3/100000})$. Thus $\|S_{0,M}\|_{12,I}=O(1)$.
By (4) the difference $Y-S_{0,M}$ has a power saving in $L^2$
and by the two bounds just given it is $O_\epsilon(R^\epsilon)$
in $L^{p_0}$. Interpolating, with $\epsilon$ sufficiently small,
gives a power saving in every fixed $L^q$, $2\le q<p_0$.
The same is true on $I_A$ by positivity and fixed density.
For any $0<p<p_0$ choose $q>\max(p,2)$ below $p_0$.
The resulting uniform $q$-moment bound and the
[weak limit on each cell](torus-hardy-grid.md#a-thinner-test-using-both-turns)
give convergence of the absolute $p$-moments by uniform integrability.
No endpoint convergence is asserted.

## Exact missing estimate

Fix any even $p=p(J)\to\infty$ in the common range of (1) and (2).
For the **specified** set $B_J$, Hardy is equivalent to
$$
 \boxed{\displaystyle
    \left(\frac1{|I_A|}\sum_{j\in I_A\cap B_J}|Y_j|^p\right)^{1/p}
                          \ll_\epsilon R^\epsilon
          \quad\text{for every }\epsilon>0.}                          \tag{10}
$$
Indeed (2) and (8) control the complementary norm by $R^{o(1)}$.
Recover the maximum with a factor at most $J^{1/p}=R^{o(1)}$
and apply the [pointwise criterion](torus-hardy-grid.md#addition-in-the-sampling-coordinate)
on the shared returns, or on any such cell containing a relatively
open set. The converse is immediate. If Hardy fails, along some
blocks $\max_I|Y_j|\ge R^\eta$ for some $\eta>0$. Then the full
moment is at least $R^{\eta p}/J$, whereas (2) costs only
$\exp(O(p\log(2p)))$ off $B_J$. Subtracting this negligible mass
in (1) proves assertion 3. In particular even the weights
$\mathbf1_{B_J}|Y_j|^p$ would approach Haar proportions in angle
on that subsequence.

The [signed convolution test](torus-hardy-convolution.md) gives
another equivalent target, a single adjacent energy ratio with
explicitly removable sets of pair gaps. The [shell construction](torus-hardy-shells.md)
shows how a sparse modification can preserve all four local prime laws,
the first mean and any specified finite list of moment bounds while
violating the pointwise estimate. Recursion and angular averaging
alone leave (10) open.

## Exact checks

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/torus_hardy_moments.py` from the repository root.
The script compares direct enumeration to the factorization formula on
$1\le m\le5000$, tests a surviving harmonic for each $1\le k\le2000$
outside $400\mathbb Z$ and checks the peak exponents by rational arithmetic.
It uses the inherited angle and grid enclosures on a fixed list of
roots and children. Neighboring roots $18532,18533$ are both shared
returns. Of their children, $148256000$ passes both tests and
$148264000$ fails both. The comparison uses no assumed transfer of
the angular conditions.

The [finite replay](../04-computation/experiments/torus_hardy_moments.py)
checks the integer four-count recursion, exponent arithmetic and
finite harmonic overlap, with [output](../04-computation/experiments/torus_hardy_moments.txt).
It has no role in inferring asymptotic bounds.
