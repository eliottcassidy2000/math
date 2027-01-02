# What exceptional alignment would cost the spectator primes

**PROVED reductions.** Use the deterministic positive vector $z$
and the matrix of the [two-factor test](torus-hardy-spectator.md#large-eigenvalues-determined-by-the-spectators).
One can eliminate the vector entirely at the cost of using an
unbounded set of **fixed** orders. Full Shannon entropy of a
probability computed from the spectator groups alone is equivalent
to Hardy's circle conjecture in that formulation. So is a bound
on the largest eigenvalue, without searching for a special
eigenvector. We prove the entropy test for the first four orders.

At the **growing** order, a rank-one quadratic form constructed
from one of the spectator groups captures a $1-O(u^{-4})$
fraction of the actual positive test, where $u$ is the bit
length of the cap index. The direction is specified without
using the complementary labels. There is also a restriction
on the locations carrying the signal.
A power excess forces nearly all the spectator mass and nearly all
the positive quadratic form into the same small set of cells,
chosen before inspecting $z$. The result holds simultaneously
through the positive recursion $80\cdot2000=20^4$. We give a
second criterion by moving the time within a short interval.

**OPEN.** No proof here excludes such concentration at all orders.
The [angular estimate](torus-hardy-angular-resonance.md) puts
the limsup at most $297/2945$. The entropy ceilings below are
necessary conditions if a positive exponent occurs.

## Probabilities on the actual cap

Use [Cassidy's $C$](torus-cassidy-constant.md#the-named-constant),
$X=C^n$, $u=1+\lfloor\log_2 n\rfloor$, $r=2u$,
$b=\lfloor n/u\rfloor$, $K=u^{10}$. Write
$$
 \mathcal H_X=\{M\ge1/2,\ t\ge\max(1,M),\ t\sqrt M\le X\},
 \qquad d\mu=\sqrt M\,dt\,dM/M .
$$
Use the [synchronized groups](torus-hardy-synchronized.md#definitions-and-statements).
Here $S$ is the full disk band, $f$ its restriction to squarefree
labels on primes $\ell\equiv1\bmod 4$ exceeding $b^4$, and $G_i$
the sum on labels of $f$ whose prime colors all lie in group $i$.
Its coefficient is $r_2(m)m^{-1/4}K^{-\omega(m)}$ before the
profile and phase. The unit label is common. All $G_i$ use the
same cap and fixed coloring. In particular
$\|G_i-f\|_p\le u^{-2}\|f\|_p$ at even orders $2\le p\le r$.

For $1\le k\le u-1$ put
$$
 B_k=\prod_{i=1}^k |G_i|^2,\quad Z_k=\int B_k\,d\mu,\quad
 dP_k=B_k\,d\mu/Z_k,\qquad A_p=\int |f|^p d\mu.
$$
Remove the primes of the first $k$ groups from $f$ to form $g$.
This depends on $k$. Use either $G=g$ or
$$
 G=\sum_{(a,b')\in\mathcal D}(a+3b'+1)d^{-3/4}V_dg,\qquad
 d=80^a2000^{b'},\quad V_dg(M,t)=g(M/d,\sqrt d\,t).
$$
Here $\mathcal D$ is any subset of nonnegative pairs containing
$(0,0)$, even changing with $n,k$. Extend below $M=1/2$ by zero.
The diagonal pair $(j,j)$ uses $d=20^{4j}$ once with coefficient
$4j+1$ before $d^{-3/4}$. Since the two prime valuations recover
the pair, the coefficient vector for $G$ still consists of
positive disk weights on a subset of labels, disjoint in prime
support from the spectators.

Uniformly in these choices, with $Y_k(G)=\int |G|^2dP_k$,
$$
 \begin{aligned}
 Z_k&=(1+O(1/u)) A_{2k},\qquad
 \|P_k-|f|^{2k}\mu/A_{2k}\|_{\rm TV}=O(1/u),\\
 Y_k(g)&=(1+O(1/u)) A_{2k+2}/A_{2k},\qquad
 Y_k(G)\asymp A_{2k+2}/A_{2k}.                                     \tag{1}
 \end{aligned}
$$
Indeed expand differences before normalizing and apply Hölder at
the indicated even orders. Prime deletion costs $o(u^{-A})$
at every norm for each fixed $A$ by
[the common prime bound (1)](torus-hardy-spectator.md#probability-and-complement).
The [nonidentity series](torus-hardy-spectator.md#the-positive-dilation-series)
has total norm cost $c<0.097$ before introducing $P_k$.
Thus $\|G-g\|_{L^2(P_k)}\le(c+o(1))(A_{2k+2}/A_{2k})^{1/2}$.
This proves both sides by the triangle inequality. No invariance
of $P_k$ under the recursion is required.

Use $\sigma_n=\log\|S\|_\infty/\log X$ and $p_0=262/27$. The
[per-cap comparison (4)](torus-hardy-spectator.md#tracking-the-exponent-at-each-cap)
and the supremum Euler bounds give
$$
 \sigma_n=\frac{\log(1+|I_r|)}{r\log X}+o(1)
   =\frac{\log(1+Y_{u-1}(G))}{2\log X}+o(1),\qquad
 \|f\|_\infty=X^{\sigma_n+o(1)},\quad \|G\|_\infty\le X^{\sigma_n+o(1)}.
$$
Hardy means $\sigma_n\to0$ by the
[cap criterion](torus-hardy-synchronized.md#a-single-growing-order-is-enough).
We use $X^{o(1)}$ in upper bounds to allow every fixed positive
power loss.

## A single direction specified by the spectators

Write $K_k$ for the matrix below, distinct from the group size
$K=u^{10}$. Use the direct sum $K_k=\bigoplus_N K_{k,N}$ of the unnormalized
block matrices
$$
 v_m=\phi(m/M)e(t\sqrt m),\qquad
 K_{k,N}=\int_{N\le M<2N}\overline v\,v^{\mathsf T}\,dP_k,
 \qquad N/2\le m\le4N .
$$
Here $N$ runs over dyadic band lengths meeting the cap. Duplicate
a coefficient in all blocks containing its label. Thus if $z$
is the coefficient vector of $G$, then $z^*K_k z=Y_k(G)$.
Choose any one spectator $i\le k$. For $G=g$ let $s$ be the
coefficient vector of $G_i$. For a dilation series use the
same prescribed series applied to $G_i$ to define $s$.
This needs only the spectator labels and the fixed prime powers
at 2 and 5. The vector for the undilated test uses none of the
nonunit primes of $g$.

Set $w=K_k s/(s^*K_k s)^{1/2}$. Uniformly in $i,k$ and in the
allowed dilations,
$$
   0\le ww^*\le K_k,\qquad
   \boxed{\quad 0\le Y_k(G)-|w^*z|^2\ll u^{-4}Y_k(G).\quad}          \tag{1a}
$$
Indeed at order $p=2k+2$ the difference between the two functions
before applying the series has norm at most
$(u^{-2}+o(u^{-2}))\|f\|_p$. The positive recursion multiplies
this bound by at most $1+c$. Apply Hölder with the $2k$
spectator slots, **including both copies of the chosen spectator**.
Using (1) gives
$$
    (z-s)^*K_k(z-s)\ll u^{-4} A_{2k+2}/A_{2k}
                           \ll u^{-4}Y_k(G).
$$
In particular $s^*K_k s>0$ for large $n$. For any test vector
$x$ the residual $x^*(K_k-ww^*)x$ is exactly
$\min_{a\in\mathbb C}\|K_k^{1/2}(x-a s)\|_2^2$ by orthogonal
projection. Use $a=1$ at $x=z$. This proves (1a) without any
assertion that $K_k$ itself is nearly rank one. The phase agrees
as well, since $|s^*K_k z-s^*K_k s|\ll u^{-2}s^*K_k s$.

For the original large-eigenvalue test take $k=u-1$ and let $E$
keep the modes in each block with
$\lambda>\sqrt N\,P_k\{N\le M<2N\}$. The same approximation holds
with $K_k$ replaced by $E K_k E$ and **absolute** residual at
most $O(u^{-4}Y_k(G))$, by contracting the difference in the
eigenbasis. If $E K_k s=0$, take the rank-one term to be zero.
The discarded energy of $z$ is $X^{o(1)}$ or less by the
[coefficient bound](torus-hardy-spectator.md#large-eigenvalues-determined-by-the-spectators).
Thus in the case $\sigma_n\to\sigma>0$ along a subsequence,
the single projected direction accounts for a $1-o(1)$ fraction
even within the exceptional spectrum. The unprojected scalar
$|w^*z|\le X^{o(1)}$ at $k=u-1$ is already equivalent to Hardy
by (1a). The direction $w$ is generally complex and depends on
the cap. Its size on the positive vector remains to be bounded.

## A local estimate right up to the boundary

Partition the cap by dyadic $N\ge1/2$, $N\le M<2N$, and by
$t\in[j/\sqrt N,(j+1)/\sqrt N)$ for integers $j$. Each nonempty
cell $D$ has bounded measure. There are $O(X\log X)$ cells.
Write $\pi_k(D)=P_k(D)$ and
$$
 D_1(\pi)=-\sum_D\pi(D)\log\pi(D)/\log X,\qquad
 D_q(\pi)=\frac{\log\sum_D\pi(D)^q}{(1-q)\log X}\quad(q>1)
$$
with zero entries omitted. Then
$$
 \sum_D\sup_D |L|^{p_0}\le X^{1+o(1)}
                 \qquad(L=f,g,G).                                  \tag{2}
$$

Here is a local proof that avoids any discretization loss from
the moving band. For fixed $p\ge2$, any $\epsilon>0$, and $M_0\ge2$
at a point $(M_0,t_0)$ in a cell, put $H=X^{-\epsilon}$.
Move along the curves
$$
 M=M_0 e^{-h},\qquad t=t_0+v h/\sqrt{M_0},
 \qquad H/2\le h\le H,\qquad 0\le v\le1/4.
$$
For large $X$ they stay inside the cap since
$(t_0\sqrt{M_0}+vh)e^{-h/2}\le t_0\sqrt{M_0}$. The Jacobian for
$d\mu$ is $h e^{-h/2}dh\,dv$. Each fixed order derivative along
$0\le h\le H$ is $O_j(X^{1/6})$ by the absolute disk bound,
since $\sqrt{m/M_0}$ is bounded on the support. Taylor expansion
to order $j-1$ thus has error $O_j(X^{1/6}H^j)$, arbitrarily
small by choosing fixed $j$ large. Evaluation at zero on
polynomials of that degree is bounded in the $L^p[1/2,1]$ norm.
Apply this fact after rescaling $h$ by $H$ and integrate in $v$.
It gives
$$
  |L(M_0,t_0)|^p\ll_{p,\epsilon}
     X^{2\epsilon}\int_{D^+}|L|^p\,d\mu + X^{-10},                 \tag{3}
$$
where $D^+$ consists of a bounded number of neighboring cells
within the cap. These enlargements have bounded overlap since
only adjacent band scales and boundedly many time steps occur.
Below $M=2$ all values are bounded. Sum (3) and use the
[untrimmed $p_0$ moment](torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap).
Its transfer to $f,g,G$ uses only the Euler operator norm
$X^{o(1)}$ and the bounded positive series, valid also at this
real order. Letting $\epsilon$ be arbitrarily small proves (2).

The same argument at a maximum gives for fixed $k$
$$
 A_{2k}\ge X^{2k\sigma_n-o(1)},\quad A_{2k}\gg_k X,\qquad
 Y_k(G)\gg X^{2\sigma_n-1/k-o(1)}.                                  \tag{4}
$$
The unit alone gives the second bound on a fixed band near one.
The third follows from the first by (1), Hölder and
$\mu(\mathcal H_X)\ll X\log X$. For $k=u-1$ we instead use
$A_{2k}^{1/(2k)}=X^{\sigma_n+o(1)}$ from the per-cap comparison.
There is no use of (3) with uncontrolled constants at growing $p$.

## The cost of alignment at growing order

Hölder and (2) give the unconditional estimate for any $k$
$$
 Y_k(G)\le X^{2/p_0+o(1)}
       \left(\sum_D\pi_k(D)^{131/104}\right)^{104/131}
       = X^{2(1-D_{131/104}(\pi_k))/p_0+o(1)}.                     \tag{5}
$$
For the actual moving law $k=u-1$ there is a stronger
**conditional localization**. Suppose $\sigma_n\to\sigma>0$
on a subsequence. Fix $0<\eta<p_0\sigma$ and keep precisely
the cells selected by
$$
                 \pi_k(D)\ge X^{-1+p_0\sigma-\eta}.                 \tag{6}
$$
Then their number is at most $X^{1-p_0\sigma+\eta}$, their
mass is $1-o(1)$, and their contribution to $Y_k(G)$ is
$(1-o(1))Y_k(G)$ uniformly in the allowed positive recursions.

Indeed $P_k$ gives mass $1-o(1)$ to $|f|\ge X^{\sigma-\delta}$
for every fixed $0<\delta<\eta/p_0$ by (1) and the growing
norm bound. By (2) at most $X^{1-p_0(\sigma-\delta)+o(1)}$
cells meet that set. Those among them failing (6) have total
mass at most $X^{-\eta+p_0\delta+o(1)}$. For the quadratic
form use (2) separately on $G$ at the same threshold. Off its
high cells the cost is at most $X^{2\sigma-2\delta}$, while on
its high cells failing (6) use the last power saving in mass
and $\|G\|_\infty^2\le X^{2\sigma+o(1)}$. This proves the claim.
In particular, splitting the entropy between kept and discarded
cells and then sending $\eta$ to zero gives
$$
       \limsup D_1(\pi_{u-1})\le 1-p_0\sigma                         \tag{7}
$$
along that subsequence. At saturation of the
[angular bound](torus-hardy-angular-resonance.md), the right side
would be $63/2945\approx0.02139$. This is a conditional ceiling,
not an estimate that the actual entropy is small.

There is a corresponding low-rank statement for the actual
matrices $K_{k,N}$ in (1a). The positive coefficient vectors $z_N$ of $G$ satisfy
$\|z_N\|_2^2\le N^{-1/2}X^{o(1)}$ and
$Y_k(G)=\sum_N z_N^*K_{k,N}z_N$. Restrict the matrices to (6).
For any fixed $A>0$ these restricted matrices admit positive
semidefinite approximations with summed operator errors $O(X^{-A})$
and summed ranks at most $X^{1-p_0\sigma+\eta+o(1)}$.
Indeed on the cell starting at $t_j$ factor off $e(t_j\sqrt m)$.
The remaining function of $m/N\in[1/2,4]$ is smooth with all
derivatives uniformly bounded since $|(t-t_j)\sqrt N|\le1$.
Apply a fixed smooth extension by a cutoff away from zero, then
a Fourier series on a fixed larger interval. For any $\gamma>0$
the first $O(X^\gamma)$ modes approximate each entry to
$O_{A,\gamma}(X^{-A-3})$ by integration by parts. The resulting
vectors lie in one fixed subspace per cell. Integrate their
outer products and use $\|v\|_2\ll\sqrt N$ and $\sum_N P_k(N\le M<2N)=1$.
Taking arbitrarily small $\gamma$ gives the stated exponent.
Discarded cells have negligible effect on the specified vectors.
No small operator norm on the discarded part is asserted.

## Two equivalent tests at fixed orders

Each of the following is equivalent to Hardy. For each test
one may pick its own unbounded set of fixed integers $k$.
Limits are as $n\to\infty$ **for each such $k$**.

1. $D_1(\pi_k)\to1$.
2. $\lambda_{\max}(K_{k,N})\le\sqrt N\,X^{o(1)}$ uniformly in $N$.

For necessity, Hardy gives $\|f\|_\infty=X^{o(1)}$ and the same
upper bound on every $G_i$ by the $r$-norm comparison. In detail,
$\|G_i\|_r\le(1+u^{-2})\|f\|_r=X^{o(1)}$. The log-coordinate
derivatives of $G_i$ are polynomial in $X$ by the trivial bound
on its coefficients. As in [the small rectangle argument](torus-hardy-spectator.md#tracking-the-exponent-at-each-cap),
a homothety toward a maximum with ratio $X^{-5}$ gives a region
of measure $\gg X^{-10}$ on which the change is $o(1)$.
Taking $r$th roots proves the claim. For fixed $k$, the density
$B_k/Z_k$ is therefore bounded by $X^{-1+o(1)}$, proving test 1.
For every complex vector $c$ on a block,
$$
 \int_{N\le M<2N}|v^{\mathsf T}c|^2\,d\mu
                  \ll X\|c\|_2^2.                                  \tag{8}
$$
At fixed $M$ majorize the time interval by a smooth bump of
width comparable to $X/\sqrt N$. The frequencies are separated
by $\gg N^{-1/2}$, so each absolute Fourier row sum is
$O(X/\sqrt N)$ by quadratic decay and $N\le X$. Integrate in
$M$ to obtain (8). This gives even $\lambda_{\max}\le X^{o(1)}$.
Conversely test 2 implies $Y_k(g)\le X^{o(1)}$ by the coefficient
norms and the logarithmic block count. Apply (4) for arbitrarily
large fixed $k$.

For the converse to test 1, let $\widetilde\pi_k$ be the cell
law of $|f|^{2k}d\mu/A_{2k}$. Its normalized Shannon entropy
differs from that of $\pi_k$ by $o(1)$ by (1). Indeed couple
the two finite laws with mismatch probability their total
variation, then bound either conditional entropy by $\log 2$
plus the mismatch probability times the log cell count.
For $2k>p_0$, put $q=p_0/(2k)<1$. By (2), bounded cell volumes
and (4),
$$
   \sum_D \widetilde\pi_k(D)^q
       \ll_k A_{2k}^{-q}\sum_D\sup_D |f|^{p_0}
       \le X^{1-p_0\sigma_n+o(1)}.
$$
Jensen applied to $\log$ under $\widetilde\pi_k$ gives
$$
   D_1(\pi_k)\le
      \frac{1-p_0\sigma_n}{1-p_0/(2k)}+o(1).                       \tag{9}
$$
More precisely, retaining $A_{2k}$ in place of its lower bound
and using (1) gives the direct link
$$
   -o(1)\le\frac{\log(Z_k/X)}{\log X}
     \le (2k/p_0-1)(1-D_1(\pi_k))+o(1).
$$
This bound controls the whole moment at order $2k$ from
the entropy at that same order. Full entropy therefore implies
$\limsup\sigma_n\le1/(2k)$.
Unbounded fixed orders prove the converse. In particular if
the new exponent were attained on a subsequence, already at
$k=5$ the normalized entropy there could be at most $1701/2356+o(1)$.

**Unconditional range.** For $k\le4$ use $q=p_0/(2k)>1$.
The same cell sum is at most $X^{1-q+o(1)}$ by $A_{2k}\gg_k X$.
Jensen now reverses the entropy bound and gives $D_1(\pi_k)=1+o(1)$.
For $k\le2$, test 2 holds by Hölder with
$\|B_k\|_{4/k}\le X^{k/4+o(1)}$ from the eighth moments.
Interpolate (8) with $|v^{\mathsf T}c|^2\ll N\|c\|_2^2$ and
divide by $Z_k\gg_k X$ to obtain
$\lambda_{\max}\le N^{k/4}X^{o(1)}$.

The concurrent [unit dominance theorem](../05-knowledge/results/cassidy_overlap_20270101/UNIT.md)
gives more for $k\le4$. Almost the entire mass is on the
single-label bands. Under the [conditional radius input](torus-hardy-angular-resonance.md#conditional-change-of-the-radius-input)
the arguments here apply with $p_0'=836/83$ and conjugate
exponent $p_0'/(p_0'-2)$. The entropy test then holds also
for $k=5$. At saturation of the corresponding conditional cap
exponent the ceiling in (7) becomes $160/9147$.

A hostile finite model has $X=L^{10}$ equal cells, one value
$L$ and the rest one. Both eighth and tenth moments have order
$X$, yet the twelfth-to-tenth ratio exceeds $L^2/2$. This is an
obstruction to extrapolating bounded-order control by moment
inequalities alone. It makes no claim of a disk realization.

## A time displacement using only the spectator groups

The concurrent [overlap theorem](../05-knowledge/results/cassidy_overlap_20270101/OVERLAP.md)
uses additional tests on the coloring and gives a stronger
upper bound even at shorter widths. The following version
at width $\sqrt M$ needs no additional coloring tests. For
any of these widths the unit bands give overlap $\gg X/Z_k$
by restricting to a fixed neighborhood of $M=1$ where
$4|\phi(1/M)|\ge1$ and to times well inside the cap.
Thus for fixed $2k>p_0$ the preceding entropy bound implies
$$
   \mathcal O_k\ge
      X^{-(2k/p_0-1)(1-D_1(\pi_k))-o(1)}.
$$
Near-full entropy gives a quantitative lower bound even for
the shorter widths.

Here is an alternative to entropy motivated by the
[short-interval obstruction (4)](../05-knowledge/results/cassidy_bias_20261231/PACKETS.md#where-a-positive-exponent-would-put-the-probability).
Let $Q_k$ be the law after adding a uniform displacement in
$[-w(M),w(M)]$ to $t$ under $P_k$, keeping $M$ fixed. Extend
the laws to all real time, without moving escaped mass back.
Take $w(M)=\sqrt M$ for the existing coloring. One may also
take $w(M)=1$ with the simultaneous refinement below.
For $\mathcal O_k=1-\|P_k-Q_k\|_{\rm TV}$ we have
$$
 \boxed{\quad
 \mathcal O_k\le X^{o(1)}(X/Z_k)^{1/(k+1)}.
 \quad}                                                            \tag{10}
$$
In particular a positive exponent $\sigma$ along a subsequence
forces $\mathcal O_{u-1}\le X^{-2\sigma+o(1)}$ there. For an
unbounded set of fixed $k$, the condition
$\mathcal O_k\ge X^{-o(1)}$ is **equivalent** to Hardy. The
necessity statement uses fixed orders.

For (10) use the set $E=\{\max_{i\le k}|G_i|>V\}$ inside the
cap. Then $P_k(E^c)\le O(X\log X)V^{2k}/Z_k$. Every spectator
has mean square $X^{o(1)}$ or less on every full displacement
interval. For $w=\sqrt M$ this follows by the spacing argument
of (8), since the [sparse label counts](torus-hardy-synchronized.md#one-deterministic-branch-for-every-test)
and the coefficient bound $M^{-1/4+o(1)}$ give total coefficient
square sum $\le X^{o(1)}$. Therefore $Q_k(E)\le k X^{o(1)}/V^2$.
Use $\mathcal O_k\le P_k(E^c)+Q_k(E)$ and
$V=(Z_k/X)^{1/(2k+2)}$. With (4) this proves sufficiency at
unbounded fixed orders. The moving bound follows from (1)
and the growing norm comparison.

For a second proof of necessity that does not use the unit
component of the overlap, assume Hardy at fixed $k$. Write $p=B_k/Z_k\le X^{-1+o(1)}$
for the density extended by zero. At each $M$ partition time
into intervals $J$ of length $w(M)$. The displaced density
on $J$ is at least half the average $\bar p_J$ over $J$.
Thus the integral of the minimum of the two densities on $J$
is at least $|J|\bar p_J^2/(2\|p\|_\infty)$. Integrate in $M$
with weight $\sqrt M/M$ and sum over the intervals meeting the
cap. Their total weighted volume is $O(X\log X)$, since even
the additional endpoint widths cost at most
$O(\int_{1/2}^{X^{2/3}} (1+\sqrt M)dM/\sqrt M)$. Cauchy and
unit total mass give the asserted lower bound.

### Simultaneously allowing unit displacement

This variant specifies a refinement of the choice of deterministic
coloring. It imposes no new assumption on prime statistics.
For each group at cap $n$ let $N_j$ count its eligible labels
with $j\le\sqrt m<j+1$, $1\le j\le 2^{n+2}$. Add the quantities
$$
         1+\sum_{j\le2^{n+2}}N_j^s\qquad (s=1,2,\ldots)
$$
to the [normalized potential](torus-hardy-colors.md#fixing-all-choices-by-finite-operations)
with weights $(n+1)^{-8}(s+1)^{-2}$. The sum over caps, groups
and moments has an effective summable tail. For fixed $s$,
$\mathbb E N_j^s\le X^{o_s(1)}$ uniformly in $j$. To see this
expand ordered tuples with repetitions. Given survival of the
preceding entries, let $D$ be their product. A further eligible
$m$ with $d=\gcd(m,D)$ survives conditionally with probability
$$
    K^{\omega(m/d)}/\sqrt{m/d}
                  \le X^{o_s(1)}\sqrt d/j.
$$
Indeed all primes exceed $b^4$ and all labels here are at most
$X^{O(1)}$ since $C>1$ is fixed. Among the $O(1+j/d)$ multiples
of each divisor $d$ in the bin we need only $d\le(j+1)^2$.
Thus $(1+j/d)\sqrt d/j\ll1$, and $D$ has $X^{o_s(1)}$
divisors by the divisor bound. Iterate this conditional sum.

On the resulting branch the prefix estimate therefore gives
$\max_j N_j\le (2^{n+2})^{1/s}X^{o_s(1)}$ for every fixed $s$.
Let $s$ be arbitrarily large to obtain $X^{o(1)}$ uniformly.
The absolute Fourier row sum for a smooth unit time majorant
is then $X^{o(1)}$ by summing the decaying kernel over these
bins. This proves the local mean square required for (10) with
$w=1$. All the original synchronization tests remain in the
potential. We do not assume a previously fixed branch already
satisfies the added tests.

**What remains.** Either a lower bound on the overlap or a
lower bound on the normalized entropy at unbounded fixed orders
would now suffice. Disjoint prime labels alone allow common peaks.
Recursing in $80,2000$ preserves the estimates in (1) and the
same selected cells in (6), so repetition of the recursion
does not by itself force decay. The [finite replay](torus-hardy-angular-resonance.md#exact-checks-and-consequences)
checks the exponents, the one-cell control and (1a) on a small
Gram matrix with disjoint positive inputs. In the Gram example
the captured energy grows as $u^6$ while the relative residual
is at most $u^{-4}$. This explains why the approximation alone
cannot supply an upper bound.
