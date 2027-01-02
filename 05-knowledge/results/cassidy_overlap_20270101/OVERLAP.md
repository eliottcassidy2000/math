# Power bounds on overlap at the actual displacement width

**PROVED reduction.** Use the [fixed coloring and fine groups](../../../research/torus-hardy-synchronized.md#definitions-and-statements), with extra simultaneous tests below. Write
$$
 X=C^n,\quad u=1+\lfloor\log_2 n\rfloor,\quad b=\lfloor n/u\rfloor,\quad
 K=u^{10},\quad r=2u,\quad H=\lfloor b^2/K\rfloor,
$$
where $C$ is [Cassidy's constant](../../../research/torus-cassidy-constant.md#the-named-constant). On $\mathcal H_X=\{M\ge1/2,\ t\ge\max(1,M),\ t\sqrt M\le X\}$ put $d\mu=\sqrt M\,dt\,dM/M$. Write $S$ for the disk band and $f$ for its restriction to squarefree labels on split primes above $b^4$. For even $2\le p\le r$ choose $p/2$ distinct fine groups $G_i$. Define
$$
 W=\prod_{i=1}^{p/2}|G_i|^2,\quad Z=\int_{\mathcal H_X}W\,d\mu,\qquad
                  dP_p=Z^{-1}W\,d\mu .
$$
Take $W=0$ off the cap. With $p=r-2$ and the first $u-1$ groups this is the [spectator probability](../../../research/torus-hardy-spectator.md#probability-and-complement).

Displace $t$ uniformly by $[-L,L]$ using the width from [the preceding criterion](../cassidy_bias_20261231/PACKETS.md#where-a-positive-exponent-would-put-the-probability). For $M\ge2$ take
$$
 \tau=\min(3/2,\log_M t),\quad
 \delta=\min\{(21/2-5\tau)/56,(3/2-\tau)/4\},\qquad L=M^{-\delta},
$$
and take $L=1$ for smaller $M$. Keep $M$ fixed and allow displacements out of the cap. Call the resulting law $Q_p$ and put
$$
  \Omega_{n,p}=1-\|P_p-Q_p\|_{\rm TV}=\int\min(dP_p,dQ_p).
$$
Total variation is the supremum over events. The dominating measure extends $\mu$ to every real $t$.

With $q=\min(p,262/27)$, one can choose the coloring once so that
$$
 \boxed{\qquad \frac{cX}{Z}\ \le\ \Omega_{n,p}\
       \le \left(\frac{X}{Z}\right)^{2/(p-q+2)}X^{o(1)} .\qquad}      \tag{1}
$$
The subpower is uniform over orders and groups. Write $\sigma_n=\log\|S\|_\infty/\log X$ on the cap. For **any** even $p=p(n)\to\infty$ through the allowed range,
$$
                   \Omega_{n,p}\le X^{-2\sigma_n+o(1)} .             \tag{2}
$$
Consequently $\Omega_{n,p}\ge X^{-o(1)}$ at one such order sequence would prove Hardy. More generally a lower bound $X^{-\gamma-o(1)}$ gives $\limsup\sigma_n\le\gamma/2$. A failure with positive exponent cannot hide in an additive $O(1/u)$ error from comparing laws.

**Scope.** The product bound uses a simultaneous choice satisfying the extra tests. The prime allocation probabilities, weights and order schedules are unchanged. For the law proportional to $|f|^p$ no choice is needed. The proof of (1) in that case uses the deterministic estimates directly.

## A local estimate for each spectator

We impose on the coloring, for every large $n$, every cap point and every fine group,
$$
     \frac12\int_{-1}^1 |G_i(M,t+Lx)|^2 dx\le X^{o(1)} .              \tag{3}
$$
Here evaluate the sums also beyond the cap. First take $f$ in place of $G_i$ and force a squarefree divisor $D$ made up of eligible primes. In $L^2([-1,1],dx/2)$ the resulting vector satisfies
$$
                 \|f[D]\|\le B\,8^{\omega(D)}D^{-3/4},
                 \qquad B=X^{o(1)}\ge1.
$$
This is the [short interval estimate for each dilation](../cassidy_bias_20261231/CELLS.md#give-each-harmonic-its-actual-interval) at harmonic one, followed by the [Euler factor bound](../cassidy_bias_20261231/PACKETS.md#a-pointwise-square-sum). Removing primes through $b^4$ costs $\exp(O(b))=X^{o(1)}$. At a forced prime the local quotient is $2z(1-z)^2$. No moment order enters $B$.

Use the auxiliary random coloring of the synchronization proof. A prime $\ell>b^4$ belongs to a specified group with probability $q_\ell=K/\sqrt\ell$. Multiply label coefficients of $f$ by $\prod_{\ell\mid m} I_\ell/q_\ell$ with $I_\ell$ the membership indicators. For $Y_\ell=I_\ell/q_\ell-1$,
$$
         G_i-f=\sum_{D>1} f[D]\prod_{\ell\mid D}Y_\ell.
$$
Take $s=2n$, expand the $s/2$ inner products and bound surviving terms by products of norms. A prime occurring once gives zero, and its absolute moments of order $j\ge2$ are at most $2q_\ell^{1-j}$. With $c_\ell=8\ell^{-3/4}$ we get
$$
 \mathbb E\|G_i-f\|^s
 \le B^s\prod_{\ell}\left(1+2\sum_{j=2}^s\binom sj c_\ell^j q_\ell^{1-j}\right)
 \le B^s\exp\big(O(s^2 u/K)\big)=\exp(o(n^2)).
$$
Indeed $s c_\ell/q_\ell\ll n/(bK)=o(1)$ and $\sum c_\ell^2/q_\ell\ll u/K$ by the prime harmonic bound. The higher order here permits a subpower absolute error for the local norm.

Take a grid of mesh $X^{-12}$ for $(M,t,L)$ with one admissible point per occupied box. There are $X^{O(1)}$ tests per group. Termwise differentiation on these boxes in each variable costs $O(X^4)$ in Hilbert norm by the coefficient bound and $m\ll X^{2/3}$. Extending from the grid costs $o(1)$. At $M=2$ the length is already a separate variable.

In the [conditional-mean construction](../../../research/torus-hardy-synchronized.md#one-deterministic-branch-for-every-test) include one plus the sum of these $s$th powers over the grid per group and cap, with the same expectation normalization and weights $(n+1)^{-8}$. There are only $O(n^2)$ added statistics at level $n$. The weighted normalized sum has finite expectation, so one can select a coloring with finite sum, retaining the earlier tests. The grid sum is then bounded by $O((n+1)^8)$ times $1+X^{O(1)}\exp(o(n^2))$. The $s$th root is subpower. This proves (3). For the global moment at $262/27$, include also the integral test there as soon as $r\ge 262/27$. The [second derivative argument for the norm](../../../research/torus-hardy-synchronized.md#forcing-small-errors-on-the-same-domain) applies to every real order between 2 and $r$. Hence the relative error still tends to zero. This is an existence argument for one fixed coloring.

## Comparing densities without a total variation error

Near $M=1$ each group has only the unit term $4\phi(1/M)e(t)$. Here $\phi$ is continuous with $\phi(1)=1$. On a fixed neighborhood its modulus after the factor 4 is at least one. Away from the first and last unit of radius, the density is unchanged by displacement. This gives the lower bound in (1).

Put $B_p=W^{1/p}$ on the cap and zero elsewhere. By the geometric-arithmetic mean inequality and (3),
$$
           B_p^2\le\frac2p\sum_i|G_i|^2,\qquad
                         \int B_p^2\,dQ_p\le X^{o(1)} .
$$
The second assertion permits points carried outside the cap. Also $\int B_p^q\,d\mu\le X^{1+o(1)}$ by the same inequality, the group norm test and [the low moments for the disk](../../../research/torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap) with the subpower Euler cost. Let $d\nu=\min(dP_p,dQ_p)$. Then
$$
         \int_{B_p>0} B_p^{-(p-q)}\,d\nu\le X^{1+o(1)}/Z .
$$
There is no $\nu$ mass at zeros. Hölder interpolating the exponents $-(p-q)$ and 2 at zero proves (1). More generally any global $q$-moment budget of order $X^{1+o(1)}$ for $B_p$, $0\le q\le p$, gives the same formula.

By [the synchronized comparison](../../../research/torus-hardy-synchronized.md#definitions-and-statements), expanding about $f$ gives $Z=(1+O(p/u^2))\|f\|_p^p$. Repeated groups in the two conjugate slots are allowed by Hölder. The [cap maximum comparison](../../../research/torus-hardy-spectator.md#tracking-the-exponent-at-each-cap) gives $\log\|f\|_p/\log X=\sigma_n+o(1)$ whenever $p\to\infty$. Its small rectangle costs only $O(1/p)$ on this scale. This proves (2). The [disk reduction](../../../research/torus-hardy-synchronized.md#a-single-growing-order-is-enough) identifies $\sigma_n\to0$ with Hardy's conjecture.

## Which overlap question is equivalent?

With the same coloring each of these statements is equivalent to Hardy.

1. For **every fixed even** $p\ge2$, $\Omega_{n,p}\to1$.
2. For an unbounded set of fixed even $p$, $\liminf_{n\to\infty}\Omega_{n,p}>0$.
3. For an unbounded set of fixed even $p$, $\Omega_{n,p}\ge X^{-o(1)}$ as $n\to\infty$.
4. Some sequence of even $p(n)\le 2u-2$ tending to infinity has $\Omega_{n,p(n)}\to1$.
5. Some such growing sequence has $\Omega_{n,p(n)}\ge X^{-o(1)}$.

The forward implication to 1 is [unit dominance under Hardy](UNIT.md). A diagonal choice gives 4 from 1. The chains $1\Rightarrow2\Rightarrow3$ and $4\Rightarrow5$ are immediate. Condition 5 suffices by (2). For 3, (1) gives $Z\le X^{1+o(1)}$ for each such fixed $p$. Euler comparison and the group bound give the same for the unrestricted $p$th moment. Use the [unbounded fixed-order criterion](../../../research/torus-hardy-positive.md#why-the-cap-tests-hardy). One may use the first eligible groups or any selection of distinct groups. It is still **OPEN** whether Hardy alone implies positive overlap at the specific fastest spectator order $2u-2$.

**Failure boundary for the interpolation step.** A local quadratic bound by itself permits a height $h$ on a fraction $h^{-2}$ of a period with zero elsewhere. Under uniform displacement over the period the law proportional to the $p$th power has overlap $h^{-2}$ with the displaced law, even though the local second moment is one. The large-$p$ coefficient 2 in (2) is sharp for this argument. A global fixed-order budget can be imposed by placing this single exceptional period among many ordinary ones.
