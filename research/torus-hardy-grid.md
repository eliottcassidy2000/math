# Hardy's bound on the tournament returns

**PROVED with cited analytic inputs.** Use the
[80-unit turn](torus-cassidy-constant.md) and its deficit
$\delta=1-\rho=0.0030608604499853316\ldots$. The two scales
$A=80$, $B=2000$ are the step and its last consecutive accepted
multiple. This note gives two results.

1. Hardy's pointwise circle conjecture is equivalent to a bound
on **four integer counts** sampled only on the accepted returns.
The same test with the appropriate observable works for the divisor
and zeta mean-square errors.
2. On those returns the three normalized tests have a joint
limiting law with a strictly positive density on all of
$\mathbb R^3$. Its density extends to an entire function.
The circle component has zero limiting covariance with each
of the other two. The law is unchanged if we take every index.

**OPEN.** At each positive exponent loss the exceptional indices
are sparse. Proving that there are only finitely many remains
necessary. There is no inference from a fixed tolerance to all
exponent losses. No priority claim is made for the limit theorem.
For prior individual distribution results see
[Lau's account of the divisor law](https://hkumath.hku.hk/~yklau/p/11.pdf).

## Prime factors and signed correlations

The [prime-factor restriction](torus-hardy-prime-factors.md)
removes tuples beyond the square-class test. It works both in
the order-160 expansion and in the [exact Gaussian sieve](torus-hardy-euler.md)
on pairs or quartets near each exceptional root. The
[autocorrelation test](torus-hardy-autocorrelation.md) uses only
one comparison at each Cassidy scale, with no variable band cutoff.
The [two endpoint estimates](torus-hardy-edges.md) give strict
gains at every fixed even order from 160 upward. The
[site estimate](torus-hardy-sites.md#untrimmed-moments-across-all-bands)
gives the untrimmed band budget through order 6.35 and improves
the high endpoint at 160. In the remaining
[thin-interval test](torus-hardy-coprime.md) one may require that
the whole product of labels be squarefree and that the labels
avoid close ratios of powers of 2 and 5. One parity of finite
blocks is tested on each successive scale.

The [reflected runs estimate](torus-hardy-mirrors.md) extends
the untrimmed band budget through 6.42. For the all-positive
assignment the [prime selection argument](torus-hardy-positive.md)
gives a median criterion at order 160 and a two-sided comparison
at all even orders. A [deterministic coloring](torus-hardy-colors.md)
gives many disjoint supports with the same growth exponents.
The [grouped colors](torus-hardy-synchronized.md) preserve a common
phase near one maximum and approximate entire moments by integrals
with a separate prime set in every slot. With the cutoff $t\sqrt M\le X$
the untrimmed budget holds through $262/27$. The
[single growing order](torus-hardy-synchronized.md#a-single-growing-order-is-enough)
criterion remains open. The [resonance count](torus-hardy-angular-resonance.md)
lowers the upper bound for that limsup to $297/2945$.
The [two-factor test](torus-hardy-spectator.md) compresses it to
large eigenvalues determined by disjoint primes and includes
all dilations $80^a2000^b$ in the coprime-pair version.
The [entropy criterion](torus-hardy-alignment.md) replaces testing
the vector by measuring the concentration of the other prime groups.

A separate [Mellin test](torus-hardy-mellin.md) locates the
unresolved signed correlation at heights between $R$ and $R^{3/2}$
up to fixed factors. The deterministic upper bounds remain open.

## Higher moments and recursive tests

The [adaptive depth test](torus-hardy-exceptions.md) forces many
exceptional chains if Hardy fails. Their ordinary chain energies
concentrate, and the missing bound concerns the rare roots alone.
For the disk component, the [moment estimates](torus-hardy-moments.md)
give untrimmed convergence for $0<p<262/27$ and angular agreement
of averages at growing moment orders. The [peak count](torus-hardy-peaks.md)
explains the endpoint. The [recursive sum](torus-hardy-chain.md)
has a Gaussian limit, including when [both angular conditions hold at
every depth](torus-hardy-shared-chain.md). A [signed convolution
criterion](torus-hardy-convolution.md) isolates the pointwise
question, and a [shell countermodel](torus-hardy-shells.md)
shows the limits of using fixed local prime data. With the signed
readings retained, [Fourier recovery](torus-hardy-recovery.md)
determines all the integer shell counts through $R^{1/3-\epsilon}$
on the adaptive returns.

The [signed pair test](torus-hardy-pairs.md) preserves the growth
exponent of each untrimmed moment on the rare roots. Its
[six-label counterpart](torus-hardy-primitive.md) imposes full
Gaussian primitivity. Three localizations of the recovery argument
use [nearby angular readings](torus-hardy-window.md),
[physical gap moments](torus-hardy-local.md), or
[small readings near a descendant](torus-hardy-descendant.md).
These differ in both the input measurements and the achievable
precision.

## The three observables

In the [classical analytic triple](https://doi.org/10.4213/rm10162e),
write $x$ for squared radius and use
$$
 \begin{aligned}
 N(x)&=\#\{(m,n)\in\mathbb Z^2:m^2+n^2\le x\},\\
 D(x)&=\#\{(m,n)\in\mathbb Z_{>0}^2:mn\le x\},\\
 M(x)&=(2\pi)^{-1}\int_0^{2\pi x}|\zeta(1/2+it)|^2\,dt .
 \end{aligned}
$$
The respective errors are $P=N-\pi x$,
$\Delta=D-x\ell(x)$ and $Z=M-x\ell(x)$ with
$\ell(x)=\log x+2\gamma-1$. Thus $Z(x)=E(2\pi x)/(2\pi)$ in
the usual zeta notation. The first two boundaries are a circle
and a hyperbola in the plane. The third problem concerns an
integral. The three constant-curvature metrics of the angle
construction have a separate role.

There is also an elementary additive third cutoff in the
[Pollock coordinates](../05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/README.md).
For positive odd $u,v$ put $s=u^2+v^2,h=uv$. The third reading
$s+2h=(u+v)^2$ gives exactly $\binom{\lfloor\sqrt x/2\rfloor+1}{2}$
ordered pairs through $x$. This degeneracy does not supply the
zeta error.

## Addition in the sampling coordinate

Set $T=80C$ for the named [Cassidy constant](torus-cassidy-constant.md#the-named-constant)
or use the variance turn $80C_+$. Define
$$
 \alpha=80/T,\quad
 \mathcal A=\{j\ge1:1-\cos(2\pi j\alpha)\le\delta\},
 \quad x_j=(\delta j)^{4/3}.
$$
Both choices make $\alpha$ irrational. Exponentiating the angle
turns addition of $j$ into multiplication of unit complex numbers.
In the real coordinate $x^{3/4}$ each step just adds $\delta$.
In particular
$$
        AB=160000=20^4,\qquad ABx_j=x_{8000j}.
$$
The intermediate arguments $Ax_j,Bx_j$ need not be grid points.
We test all four counts together whenever the **initial** index is
accepted. The accepted indices have density $\arccos(\rho)/\pi$ by
equidistribution. They have bounded gaps since the inverse iterates
of the open acceptance arc under the irrational rotation cover the
compact circle and admit a finite subcover. Thus successive accepted
arguments have gaps $O(x^{1/4})$.

For any function $F$ write
$$
 L F(x)=F(x)-F(Ax)/A-F(Bx)/B+F(ABx)/(AB).
$$
It kills both $x$ and $x\log x$. Its two factors are the operators $F\mapsto F-F(q\,\cdot\,)/q$,
$q=A,B$. This extends the
[checkerboard inversion](../05-knowledge/results/gauss_circle_odd_star_20261207/ODD-TWIST.md).
For the disk, multiplication by $4(2+i)$ and $4(2+i)^3$ realizes
the two dilations in squared norm. For divisors the integer
$AB\,LD(x)$ equals the sum over $mn\le ABx$ of
$(1-A[A\mid m])(1-B[B\mid n])$, by expanding the product.
For the disk it is safer to compose the two dilation operators.
The Gaussian ideals are nested, so intersecting their membership
tests would give the wrong fourth term.

**Pointwise criterion.** For $F=N,D,M$ separately and its error
$R=P,\Delta,Z$ respectively, the following are equivalent:
$$
 \begin{aligned}
  &R(x)\ll_\epsilon x^{1/4+\epsilon}\quad(x\ge1,\ \forall\epsilon>0),\\
  &\left|F(x_{8000j})-80F(2000x_j)-2000F(80x_j)+160000F(x_j)\right|
       \ll_\epsilon j^{1/3+\epsilon}\quad(j\in\mathcal A,\ \forall\epsilon>0).
 \end{aligned}
$$
The expression is $AB\,LR(x_j)$. The forward implication is
immediate after rescaling $\epsilon$.

For the reverse, each $R(x)=O(x^{3/4})$. The unit square area
bound for $P$ and splitting $mn\le x$ at $\sqrt x$ for $\Delta$
even give $O(\sqrt x)$. For $Z$, the continuous square-integral
estimate in [Ivić, (1.6)](https://arxiv.org/pdf/math/0603491#page=2)
gives $\int_X^{3X}Z^2\ll X^{3/2}$. Bound either sign of $Z(x)$
by averaging on the appropriate side over length $\sqrt x$,
using monotonicity of $M$ and main-term variation
$O(\sqrt x\log x)$. This suffices.

Fix $1/4<\theta<3/4$. On the grid the assumed bound gives
$|LR|\le c x^\theta$. For any large $x$ take neighboring
accepted arguments $y_-\le x\le y_+$. Monotonicity of $F$ gives
$$
 |R(x)|\le\max_\pm |R(y_\pm)|+O(x^{1/4}\log x).
$$
Substitute the equation for $LR(y_\pm)$ on the right. The
absolute weight on a power $x^s$ is at most
$$
 (1+o(1))\{A^{s-1}+B^{s-1}+(AB)^{s-1}\}<0.6
 \qquad(\theta\le s\le3/4)
$$
for all large $x$. The three new arguments all exceed $x$.
Starting with the crude $C_0 x^{3/4}$ bound, iteration therefore
gives $|R(x)|\le c' x^\theta\sum_{k<m}0.6^k+
C_0(0.6)^m x^{3/4}$. Let $m$ tend to infinity. This proves the
reverse implication even for the integral observable.

The power $4/3$ is sharp for interpolation based only on monotonicity
and the main term. On $y_j=j^b$ with $b>4/3$, use the staircase
$\lfloor\pi y_j\rfloor$ on $[y_j,y_{j+1})$. It has bounded error at
the samples and errors of order $x^{1-1/b}$ at midpoints. This
example addresses interpolation of the unfiltered observable only.

## Joint law on the accepted indices

Use the convention that arithmetic functions vanish on nonintegral
arguments. Put
$$
 \mathcal B a(m)=a(m)-a(m/A)-a(m/B)+a(m/(AB)).
$$
Set $b_1=\mathcal B r_2$, $b_2=\mathcal B\tau$,
$b_3=\mathcal B[(-1)^n\tau(n)]$, where $r_2(n)$ denotes the full
signed ordered representation count and $\tau$ the divisor count.
For each squarefree $d$ take an independent uniform $U_d$ modulo 1.
Write $u_m=lU_d$ for $m=dl^2$. Define a real vector by the
mean-square convergent series
$$
 \mathcal Y=\sum_{m\ge1}\frac{1}{\pi m^{3/4}}
 \begin{pmatrix}
 b_1(m)\cos(2\pi u_m-3\pi/4)\\
 b_2(m)\cos(4\pi u_m-\pi/4)/\sqrt2\\
 b_3(m)\cos(4\pi u_m-\pi/4)/\sqrt2
 \end{pmatrix}.                                                   \tag{1}
$$
The use of the **same phase** for all three components matters.
The bound $r_2(n)\le4\tau(n)\ll_\epsilon n^\epsilon$ follows
from Gaussian factorization and the elementary divisor bound.
For the latter, $a+1\le 2^a\le p^{a\epsilon}$ for all large primes,
and each of the finitely many other primes costs a bounded factor.
Square summability and within-component orthogonality now suffice.

**Theorem.** Uniformly sampling $J<j\le2J$ or uniformly sampling
the accepted indices there, as $J\to\infty$ the vector
$$
 Y_j=x_j^{-1/4}(LP(x_j),L\Delta(x_j),LZ(x_j))
$$
converges in distribution to (1), with convergence of first and
second moments. The limiting vector has mean zero and
$$
 \operatorname{Cov}(\mathcal Y)=\frac1{4\pi^2}
 \sum_{m\ge1}m^{-3/2}
 \begin{pmatrix}
 2b_1(m)^2&0&0\\
 0&b_2(m)^2&b_2(m)b_3(m)\\
 0&b_2(m)b_3(m)&b_3(m)^2
 \end{pmatrix}.                                                   \tag{2}
$$
This follows from orthogonality once convergence is proved. At
a frequency shared by the circle and either other component the
phases differ by $\pi/2$, including when the circle index is four
times a divisor index. This proves zero covariance without
assuming independence. The same theorem holds without the filter,
using $a$ in place of $\mathcal B a$.

### Moving the zeta comparison onto the sparse grid

Set $\Delta^*(x)=-\Delta(x)+2\Delta(2x)-\Delta(4x)/2$.
Use [Ivić, (1.3)–(1.4)](https://arxiv.org/pdf/math/0603491#page=2)
for the continuous estimate
$$
 \int_X^{2X}|Z(x)-\Delta^*(x)|^2\,dx\ll X^{4/3}\log^3 X .
$$
We need actual samples, so a continuous mean square alone does not
suffice. Take $X=x_J$ and a fixed multiplier $a\in\{1,A,B,AB\}$.
The points $y=a x_j$ have spacing $\asymp X^{1/4}$.
On either side of $y$ take an interval of length $H=X^{7/36}$.
Their interiors are eventually disjoint across all $j$ for fixed $a$.
The main term of $M$ varies by $O(H\log X)$ and $\Delta^*$ varies
by $O_\epsilon(H X^\epsilon)$ using its divisor expression.
By monotonicity of $M$, with $Q=Z-\Delta^*$, the right interval
bounds $Q(y)$ above and the left bounds it below by the corresponding
averages with this tolerance. Hence
$$
 \frac1J\sum_{J<j\le2J}\frac{|Q(a x_j)|^2}{X^{1/2}}
 \ll_\epsilon
 \frac{X^{4/3+\epsilon}}{JHX^{1/2}}+
 \frac{H^2 X^\epsilon}{X^{1/2}}
 \ll_\epsilon X^{-1/9+\epsilon}.                                \tag{3}
$$
Positive density gives the same estimate for the accepted average.
We may replace $Z$ by $\Delta^*$ in the mean-square approximation.

### Frequencies and the discrete off-diagonal

Use the following truncated formulae with $1\ll N_0\ll y$.
After division by $y^{1/4}$ the three sums for $P,\Delta,\Delta^*$
are (1) with $m\le N_0$, $u_m=\sqrt{my}$ and coefficients
$r_2(m),\tau(m),(-1)^m\tau(m)$ before applying $\mathcal B$,
up to $O_\epsilon(y^{1/4+\epsilon}N_0^{-1/2}+y^{-1/4}N_0^\epsilon)$.
For the circle see
[Popov, (1.5)–(1.8)](https://doi.org/10.1070/IM8341).
For the normalization $4\pi\sqrt{my}$ of the two divisor formulae
see [Ivić–Zhai, Lemma 4](https://arxiv.org/pdf/1502.00406#page=8)
and [Ivić, Lemma 2](https://arxiv.org/pdf/math/0603491#page=5).
One can also recover the third coefficient directly from
$-\tau(m)+4\tau(m/2)-2\tau(m/4)=(-1)^m\tau(m)$.

Put $R=\sqrt X$, $N_0$ at argument $y=a x_j$ equal to
$\lfloor R^{6/5}/a\rfloor$. All remainders are
$O_\epsilon(R^{-1/10+\epsilon})$. In $LF$ the multiplier $1/a$
times $(a x_j)^{1/4}(m/a)^{-3/4}$ is exactly
$x_j^{1/4}m^{-3/4}$. Collecting equal frequencies gives
$\mathcal B$ and a common cutoff $N=\lfloor R^{6/5}\rfloor$.

Write $\mathrm e(t)=\exp(2\pi i t)$. For $h\ne0$ with
$|h|\le4\sqrt N$,
$$
 \left|\frac1J\sum_{J<j\le2J}\mathrm e(h\sqrt{x_j})\right|
 \ll_\delta \frac{\sqrt{|h|}}R+
                       \frac1{\sqrt{R|h|}} .                    \tag{4}
$$
Indeed the absolute second derivative has size
$\lambda\asymp |h|R/J^2$ and $J\asymp_\delta R^{3/2}$.
For the second derivative estimate split the monotone first
derivative at distance $\sqrt\lambda$ from integers. Each of
$O(1+J\lambda)$ nearby integers costs $O(1+\lambda^{-1/2})$
sites. On each remaining interval the exponential sum is
$O(\lambda^{-1/2})$ by telescoping with the inverse of
$\mathrm e(f(j+1)-f(j))-1$. The increments are monotone and this
inverse has size and total variation $O(\lambda^{-1/2})$
between the two endpoint cutoffs, by its cotangent formula.
Discard at most two endpoints per interval. This proves (4).

In the squared norm of a component tail use
$h=\sqrt m\pm\sqrt n$ or twice that expression, excluding $h=0$.
With absolute coefficient bounds the total cost of (4) is
$$
 \ll_\epsilon R^{-1}N^{3/4+\epsilon}
           +R^{-1/2}N^{1/4+\epsilon}=o(1).
$$
For the first term sum $m^{-3/4}$ twice and use the largest
possible $\sqrt{|h|}$. For the second, for $m>n$ use
$|\sqrt m-\sqrt n|^{-1/2}\ll m^{1/4}(m-n)^{-1/2}$ and
$\sum_{n<m}n^{-3/4}(m-n)^{-1/2}\ll m^{-1/4}$
by splitting at $m/2$. The equal-index plus terms have a
convergent weighted sum. Thus for any fixed $L_0$ the mean
square of the tail above $L_0$ is
$O_\epsilon(L_0^{-1/2+\epsilon})+o(1)$ including the diagonal.
Restricting this **nonnegative squared norm** to the accepted
indices costs at most a constant. We did not take absolute values
of a high-moment expansion near the
[resonance obstruction](../05-knowledge/results/gauss_circle_odd_star_20261207/RESONANCE.md).

### Why selecting the angle preserves the law

For finitely many squarefree $d$, the vector
$(j\alpha,(\sqrt{d x_j})_d)$ is equidistributed modulo one.
In a nonzero integer Fourier mode with nonzero square-root part,
the coefficient of $\sqrt{x_j}$ is nonzero by rational
independence of square roots of distinct squarefree integers
(they belong to distinct sign characters in the multiquadratic
field). Adding a linear phase does not change the second derivative
in (4). For the angle alone use the geometric sum and irrationality.
This proves equidistribution by approximation with trigonometric
polynomials. The return arc has boundary of measure zero, so the
fixed cutoff has the independent phase law even after selection.
Now let $L_0\to\infty$. The tail bounds, (3) and Cauchy–Schwarz
transfer the law against bounded Lipschitz tests and also transfer
all first and second moments. This proves (1)–(2).

## A thinner test using both turns

In fact the pointwise criterion and the same joint law hold
conditionally on **any one** of the four cells determined by
the [two acceptance rules](torus-cassidy-constant.md#two-close-turns-different-return-sets).
In particular one may test only their intersection, with density
within $1/(3\cdot10^{11})$ of
$(\arccos(\rho)/\pi)^2$, about $0.06206\%$ of the indices.

Indeed all four cells have strictly positive measure in the closed
orbit subgroup of the two linear frequencies by the disagreement
bounds. Their boundaries have measure zero. Each contains a
nonempty relatively open subset, so each has bounded return gaps
by the same compactness argument. This is enough for the pointwise
interpolation. For the law, a Fourier mode in the two rotations
adds a linear phase in (4). If the square-root part vanishes,
the geometric sum yields exactly the character integral on the
closed subgroup. Thus the square-root phases become independent
of the pair of rotations in the limit, whether or not the two
rotations have an integer relation. The bounds on squared tails
transfer to every one of these positive-density sets.

## Every real triple is in the support

**PROVED.** The law (1) has a strictly positive density at every
real triple, with an entire extension to $\mathbb C^3$. This
uses the first, second and fourth harmonics at one squarefree
index. It works both with and without the filter.

Let $Y_d$ be the vector from a single squarefree $d$. It has mean
zero, and uniformly
$\|Y_d\|_\infty\ll_\epsilon d^{-3/4+\epsilon}$ by summing the
absolutely convergent series in $l$ in (1). Suppose $r_2(d)>0$.
For a real vector $h$ the cosine projections of $h\cdot Y_d$ at
harmonics $1,2,4$ have the following coefficients, up to fixed
nonzero numerical factors and a common $d^{-3/4}$:
$$
      r_2(d)h_1,\qquad
      \tau(d)(h_2-h_3),\qquad
      \tau(4d)(h_2+h_3).
$$
For harmonic 1 project onto phase $-3\pi/4$. For 2 and 4 project
onto phase $-\pi/4$, eliminating any circle contribution. The
divisor indices are $d,4d$. Neither can be divisible by 80 or
2000 since $d$ is squarefree, so the filter leaves these
coefficients unchanged. Orthogonality now gives
$$
             \operatorname{Var}(h\cdot Y_d)
                \gg d^{-3/2}|h|^2.                              \tag{5}
$$

There are enough such indices even if we separate the odd and
even ones. For large $Y$ use the elementary disk count at $Y/2$
and remove even norms using $(a,b)\mapsto(a+b,a-b)$.
This gives $\gg Y$ representations of odd $n\le Y/2$.
The divisor bound with exponent $1/200$ gives at least
$\gg Y^{199/200}$ distinct such $n$. Write $n=dl^2$.
Gaussian factorization shows $r_2(d)>0$ as every prime
$3\bmod4$ occurs to even order in $n$. Those with
$d<Y^{19/20}$ number at most
$\sum_{d<Y^{19/20}}\sqrt{Y/d}=O(Y^{39/40})$.
For every remaining $d$ there are at most $Y^{1/40}$
choices of $l$. Thus there are $\gg Y^{97/100}$ odd squarefree
indices between $Y^{19/20}$ and $Y/2$ with positive $r_2$.
Their doubles supply as many even squarefree indices up to $Y$.

Take $Y=|h|^{3/2}$ for large $|h|$. On these indices
$|h|\|Y_d\|_\infty=o(1)$ by the same $1/200$ bound.
Squaring a characteristic function using an independent copy
and applying $1-\cos t\gg t^2$ for $|t|\le1$, (5) gives
$$
 |\mathbb E\exp(i h\cdot Y_d)|\le
             \exp(-c |h|^2 d^{-3/2}).
$$
By independence, each parity subseries has characteristic function
bounded for large $h$ by
$$
 \exp(-c'|h|^2 Y^{-3/2+97/100})=\exp(-c'|h|^{241/200}).
$$
Fourier inversion then converges absolutely even at complex
arguments and locally uniformly there with all derivatives.
Each parity law has a nonnegative real analytic density of mass one.
Its positivity set is open and dense since a nonzero analytic
function cannot vanish on an open set. At every real vector the
convolution of the two densities is strictly positive, by
intersecting one positivity set with the translated reflection
of the other. The full density is entire by the same Fourier bound.

## Running the same test on the rooted tournament

The [four switch readings](../05-knowledge/results/cassidy_tournament_20261229/MASK.md)
also appear in the [one-sided shell energies](../05-knowledge/results/cassidy_tournament_20261229/ENERGY.md).
Let $R_{ab}(x)$ sum the period-12 rooted cycle indicator
$w(5^a7^b d)$ over positive $dm\le x$, $d$ odd, for $a,b\in\{0,1\}$.
Here $w(3)=1$ is restored. Write
$$
 G'(x)=4\sum_{a,b}(-1)^b R_{ab}(3x)+2,\qquad
 D'(x)=\sum_{a,b} R_{ab}(6x).
$$
Primes on these symbols label counts. The two identities needed are
$$
 G'(x)=N(3x)+N(x),\qquad
 D'(x)=D(6x)-D(3x)+3D(2x)-3D(x).
$$
Indeed on units modulo 6 the signed sum of weights is
$\chi_{-4}(d)$ and the unsigned sum is 1 by checking the four
residues modulo 12. On odd multiples of 3 the two sums are 0
and 4. Now use $r_2(n)/4=\sum_{d\mid n}\chi_{-4}(d)$ by
Gaussian factorization. Removing multiples of 3 from the signed
sum adds a copy at one third the argument. This proves both
formulas including the origin correction. In particular both
counts are nondecreasing, although one uses signed observations.

The four-count criterion for $G'$ alone is equivalent to Hardy.
Its main term is $4\pi x$, and the error $P(3x)+P(x)$ recovers
$P(x)$ by successively subtracting at $x/3,x/9,\ldots$ down
to bounded arguments. For $D'$ the main term is a combination
of $x\log x,x$ and the error is the same four-term combination
of $\Delta$. A power bound with exponent in $(0,1)$ recovers
$\Delta$ by the [mask inversion](../05-knowledge/results/cassidy_tournament_20261229/MASK.md#main-terms-and-the-inverse-at-increasing-scales).
Explicitly, remove $I-T_2$ by summing downwards at successive
halves, where $T_p f(x)=f(x/p)$. For $v=(I+3T_3)\Delta$ solve
$\Delta(x)=v(3x)/3-\Delta(3x)/3$ upwards. Both resulting
geometric sums converge by the exponent range and the crude
bound at infinity.

The joint law, angular restrictions and positive density theorem
hold also when using these two centered counts together with $Z$.
In (1)–(2) replace the first two coefficients by
$$
 b'_1(m)=3b_1(m/3)+b_1(m),\qquad
 b'_2(m)=6b_2(m/6)-3b_2(m/3)+6b_2(m/2)-3b_2(m).
$$
The finite list of dilations permits the same common frequency
cutoff. To verify (5), take squarefree $d$ with $r_2(d)>0$,
so $3\nmid d$. The first harmonic is unchanged. At the second
and fourth harmonics, after removing their common powers of
$m$ and numerical factors, the two rows of divisor and zeta
coefficients are the rows of
$$
 \begin{cases}
 \tau(d)\begin{pmatrix}-3&-1\\3&3\end{pmatrix},&d\text{ odd},\\[2mm]
 \tau(d/2)\begin{pmatrix}0&2\\6&4\end{pmatrix},&d\text{ even}.
 \end{cases}
$$
Both matrices are invertible. Thus even after observing the
tournaments through these two sums, no linear combination
eliminates a direction of the limiting law.


## What this says about Hardy

Every nonempty fixed open box with finite sides is visited by a
positive limiting proportion of the accepted indices. In particular
no constant bound on the normalized disk test works, even on the
returns. At the same time, for each $\eta>0$ at most
$O_\eta(J^{1-2\eta})$ accepted indices in $(J,2J]$ have
$|Y_j|>J^\eta$, by the bounded second moments. The simultaneous
pointwise conjectures would require **no** such indices for all
sufficiently large $J$, for every $\eta>0$. For Hardy alone only
the first component matters.

This explains two roles of the deficit. As a grid coefficient any
fixed positive number works. As an angular tolerance any fixed
nonempty arc works. The value $1-\rho$ selects the particular
25-return window and the scale arithmetic. Neither role justifies
taking one fixed loss in the exponent. A sufficient strengthening
would be $\sum_{J<j\le2J,\ j\in\mathcal A}|Y_{j,1}|^{2k}
\ll_{k,\epsilon}J^{1+\epsilon}$ for arbitrarily large fixed $k$,
since the largest term is bounded by the sum. This is equivalent
to the pointwise target when the implied constants may depend on
$k,\epsilon$. The second-moment proof above does not give that
strengthening.

The [exact replay](../04-computation/experiments/torus_cassidy_constant.py)
checks the four disk and divisor counts on six test indices,
with [integer outputs](../04-computation/experiments/torus_cassidy_constant.txt).
It certifies the sample floors by cubing rational endpoints and
checks the two tournament identities at integer arguments 1 through 256.
The distribution and interpolation arguments are analytic proofs,
independent of this finite check.
