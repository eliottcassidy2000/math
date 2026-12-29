# A Gaussian limit across recursive tournament returns

**PROVED with the same analytic inputs as the [individual moments](torus-hardy-moments.md).**
The arithmetic of the filter produces an exact reverse martingale
difference in the limiting phase model. The corresponding normalized
sum of the *actual* errors at a logarithmically growing number of
depths has a Gaussian limit on shared returns, with convergence of
its variance. Its high moments can be evaluated off a common
exceptional set. The pointwise estimate for a single exceptional
root remains **OPEN**.

The [all-depth return theorem](torus-hardy-shared-chain.md) also
permits simultaneous conditioning on both angles at every depth
for a growing sublogarithmic chain.

## The smallest multiplier that kills every block

Use $\delta,x_j,R,I_A,Y_j,b(n),S$ as in the
[setup](torus-hardy-moments.md#setup-and-main-estimates).
If $m=2^a5^t u$ with $(u,10)=1$, then
$r_2(m)= (t+1)r_2(u)$ by the two-square formula. Thus
$$
  b(160000m)=r_2(160000m)-r_2(2000m)-r_2(80m)+r_2(m)
            =[(t+5)-(t+4)-(t+2)+(t+1)]r_2(u)=0.                    \tag{1}
$$
For squarefree
$d$, $160000\mid d l^2$ iff $400\mid l$. Consequently every
surviving harmonic has index outside $400\mathbb Z$. This is sharp for
the single averaging step in the following sense. An integer $k$
kills *every* block by averaging over the $k$ preimages of
multiplication by $k$ exactly when $400\mid k$ (for positive $k$).

For any $l$ write $l^2=2^a5^t u$ with $(u,10)=1$. Then $u$
is itself a square and $r_2(u)>0$. If $16\nmid k$, choose $l$ a multiple of $k$ with the same
2-adic valuation and with $v_5(l)\ge2$. Use $d=1$.
Put $a=2v_2(l)<8$ and $t=2v_5(l)\ge4$. If $a<4$ the coefficient
$b(l^2)/r_2(u)$ is $t+1$, and if $4\le a<8$ it is $3-t$.
If $16\mid k$ but $25\nmid k$, use $l=k$, $d=1$ and $t=0$ or $2$.
Now $b(l^2)/r_2(u)=1$. Thus a nonzero harmonic survives the proposed
averaging in each case. This assertion concerns the disk filter,
not an arbitrary square-root series.

On the product of independent uniform circles write
$T(U)_d=400 U_d\bmod 1$. Conditional on $T U$, the preimages are
uniform in each coordinate. Averaging an $l$th harmonic over them
kills it unless $400\mid l$. From (1), for every cutoff $M$,
$$
    \mathbb E[S_M^*(U)\mid T U]=0,\qquad
    \mathbb E[S(U)\mid T U]=0.                                    \tag{2}
$$
The second assertion follows by $L^2$ convergence. The same is
true for any subset of harmonics. Consequently the process
$S(T^s U)$ has zero conditional mean given the whole state
$T^{s+1}U$. The sigma fields decrease with $s$. In particular
the process has pairwise orthogonal terms and variance per term
$$
             v=\frac1{2\pi^2}\sum_{n\ge1}b(n)^2 n^{-3/2}>0.
$$
This does not assert independence of different depths. The
physical dilation is exactly $x_{8000j}=400^2 x_j$, so the phase
map of the disk filter is precisely this $T$.

## Uniform high moments for linear combinations

Fix $0<\sigma<1/5$, put $L=1+\lfloor\sigma\log_{400}R\rfloor$
and use **any** real weights $w_0,\ldots,w_{L-1}$ with
$\sum_s w_s^2=1$, allowed to vary with $J$ but fixed across roots.
Write
$$
   Z_j=\sum_{s<L}w_s Y_{8000^s j},
   \qquad Z^*=\sum_{s<L}w_s S(T^s U).
$$
Then $\mathbb E_{I_A}Z_j=o(1)$ and
$\mathbb E_{I_A}Z_j^2=v+o(1)$ with all roots retained. For the
**same** $B_J$ as in [the common deletion](torus-hardy-moments.md#growing-orders-with-one-common-deletion),
uniformly for even $2\le p\le\frac14\sqrt{\log_2\log R}$,
$$
  \mathbb E_{I_A}\big[\mathbf1_{j\notin B_J}|Z_j|^p\big]
            =(1+o(1))\,\mathbb E|Z^*|^p\le (C_1\sqrt p)^p.           \tag{3}
$$
In particular the moment estimate for the normalized sum has
**no growing factor in the number of depths**.

First, for a single squarefree block of sup norm $\le B_d$,
condition on the next state in (2). The exponential moment of
$tw_s$ times that block is bounded conditionally by
$\exp(t^2w_s^2 B_d^2/2)$ by convexity. Remove the earliest term
first and iterate. Independence **between blocks** then gives
a bound $\exp(t^2\sum_d B_d^2/2)$, initially for finite cutoffs.
The bounds used in [(8) of the moment proof](torus-hardy-moments.md#the-comparison-series)
give $\sum B_d^2<\infty$ and $O_\epsilon(M^{-1/2+\epsilon})$
for the squared bounds on the tails. Hence, with
$Z_M^*=\sum_s w_s S_M^*(T^s U)$,
$$
      \|Z^*\|_p\ll\sqrt p,\qquad
      \|Z^*-Z_M^*\|_p\ll_\epsilon \sqrt p M^{-1/4+\epsilon}.          \tag{4}
$$
Both $Z^*$ and $Z_M^*$ have $L^2$ norms bounded below by the
first harmonic, by orthogonality across depths.

## Mixed frequencies at different powers of 400

Let $M=\lfloor\exp(\sqrt{\log R})\rfloor$ and
$Z_{j,M}=\sum_s w_s S_{s,M}(j)$. We need the analogue of (9)
of the moment proof for $Z_{j,M}$ in place of one depth.
For $1\le m\le\frac12\sqrt{\log_2\log R}$ the frequencies are
$$
      h=\sum_{i=1}^m\pm D_i\sqrt{n_i},\qquad
      R^\sigma\ge D_1\ge\cdots\ge D_m\ge1,\qquad
      D_i=400^{s_i},\quad n_i\le M .
$$
If $h\ne0$ then $|h|\ge R^{-o(1)}$ **uniformly in the depths**.
A direct norm estimate using the largest $D_i$ would lose this.

To see the claim, discard the longest initial segment summing to
zero, and relabel. All remaining partial sums $h_i$ are nonzero.
Put $K=2m\sqrt M$, using the original $m$. Start with
$|h_1|\ge D_1$ and $L_1=1$. If $|h_i|\ge D_1/L_i$ and
$D_{i+1}<D_1/(K L_i)$, all remaining terms together have size
at most $D_1/(2L_i)$ and we are done. Otherwise
$D_1/D_{i+1}\le K L_i$. Divide $h_{i+1}$ by $D_{i+1}$.
The quotients of the powers are **integers**, so the result is
a nonzero algebraic integer with all conjugates bounded by
$K^2 L_i$ and degree at most $2^{i+1}$. Its norm gives
$|h_{i+1}|\ge D_1/L_{i+1}$ with
$L_{i+1}=(K^2 L_i)^{2^{i+1}}$. For $m\ge2$ this recurrence gives
$\log L_m\le 2^{m^2+2m}\log K$ by induction, with the same upper
bound for all earlier stages. This is $o(\log R)$ in the stated
range. The case $m=1$ is immediate.

Now the second derivative estimate (5) of the moment proof with
$D=1$ and $|h|\le m R^\sigma\sqrt M$ costs $O(R^{-1/2+o(1)})$
per nonzero frequency, including after a linear twist.
The sum of absolute coefficients is
$\le(C_2\sqrt L M^{1/4})^m=R^{o(1)}$. The zero frequencies are
exactly the independent **block** averages with the common
powers $400^s$ retained. Therefore for every real $z$,
$$
     \mathbb E_I e^{2\pi i z j} Z_{j,M}^m
        =(\mathbb E_I e^{2\pi i z j})\mathbb E(Z_M^*)^m
                         +O(R^{-1/2+o(1)}).                         \tag{5}
$$
For even $m$ the same positive sandwich for $I_A$ applies as in
the individual proof. For $m=1$ use Cauchy–Schwarz with the
bounded second moment to approximate the gate in $L^2$.

By (4) of the individual proof,
$\|Z_j-Z_{j,M}\|_{2,I_A}\ll_{\epsilon,A,\sigma}
\sqrt L(M^{-1/4+\epsilon}+R^{-c_\sigma/2})=o(1)$.
This gives the asserted untrimmed first and second moments.
On the complement of $B_J$ we have
$|Z_j-Z_{j,M}|\le\sqrt L M^{-1/16}$.
Cauchy–Schwarz with (5) at $m=2p$ makes the omitted contribution
of $Z_{j,M}^p$ negligible relative to its moment, as in the
individual proof. This proves (3) using (4).

## Gaussian limit on the actual shared returns

Take $w_s=1/\sqrt L$ for all $s$. Then, with uniform sampling of
$j\in I_A$ and **without deleting any roots**,
$$
          \boxed{\displaystyle
          \frac1{\sqrt L}\sum_{s=0}^{L-1}Y_{8000^s j}
                        \ \Longrightarrow\ \mathcal N(0,v).}        \tag{6}
$$

First consider the model $Z^*$. Approximate $S$ in $L^2$ by a
finite harmonic sum, then by its conditional expectation $F$
given the first $b_0$ base-400 digits of each of the finitely
many relevant $U_d$. The second approximation converges by
uniform continuity. It still has zero conditional mean given
$T U$. Indeed averaging over the first digit in each coordinate
gives the conditional mean of the finite sum given digits 2
through $b_0$, which is zero by (2). Hence the normalized sums of
$S-F$ have $L^2$ norm exactly $\|S-F\|_2$ at all lengths by
orthogonality.

For fixed $F$, the bounded terms $F(T^s U)$ at groups of indices
separated by at least $b_0$ depend on disjoint independent digits.
Take blocks of length $\lfloor L^{1/3}\rfloor$ separated by gaps
of $b_0$ indices. The omitted indices, including the final partial
block, have number $o(L)$ and contribute $o(1)$ in normalized
$L^2$ by orthogonality. The remaining block sums divided by
$\sqrt L$ are independent, centered and bounded by $O_F(L^{-1/6})$,
with total variance tending to $\|F\|_2^2$. Expanding their
characteristic functions through degree two gives the Gaussian
limit, since the sum of absolute third moments is bounded by the
maximum absolute bound times the total variance. Let the
approximation error tend to zero. This proves the model limit
with variance $v$, and (4) gives convergence of each fixed moment
by uniform integrability.

For the physical truncated sums, (5) transfers every fixed
moment to $I_A$. For odd $m$ use Cauchy–Schwarz and (5) at
$2m$ to control the error in approximating the gate by a fixed
trigonometric polynomial. The Gaussian moments determine the
law, for instance by Taylor expansion of the characteristic
function with the even-moment remainder. Finally the untrimmed
$L^2$ comparison just proved transfers the distribution to $Z_j$.
This proves (6).

The digit cancellation is exact for a uniform phase conditioned
on the next state. The physical roots sample a deterministic
orbit, for which (5) supplies only a finite-order approximation
at the stated cutoff. Inferring (2) as an exact conditional
identity for those roots would bypass the very
[exceptional contribution](torus-hardy-moments.md#exact-missing-estimate)
that still needs bounding.
