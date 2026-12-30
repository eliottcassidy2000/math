# A signed critical-line pair test at the exceptional returns

**PROVED reduction.** Hardy is equivalent to cancellation in a
specific pair integral on one critical line, in middle height
bands only and at the actual exceptional roots. One may delete
a growing range of neighboring heights. The remaining **signed**
estimate is **OPEN**.

The distinction between the data of a completed function and
a bound on its modulus in
[constantterm/gln, Challenge.lean](https://github.com/constantterm/gln/blob/main/Challenge.lean#L23751-L23778)
suggests this test. The [solution entry point](https://github.com/constantterm/gln/blob/main/Results/Main.lean#L127-L137)
is separate from the challenge statements. No claim from that project
is an input.

## The degree-two function

Let $N(x)$ be the closed disk count including the origin,
$P(x)=N(x)-\pi x$, and $Q=(1,80,2000,160000)$ with signs
$c_q=(1,-1,-1,1)$. Put
$$
 Lf(x)=\sum_q c_q f(qx)/q,\qquad
 B(s)=(1-80^{s-1})(1-2000^{s-1}).
$$
Here $B(s)$ is a multiplier, distinct from the set of exceptional
roots below. Put
$$
 Z(s)=\sum_{n\ge1}\frac{r_2(n)}{4n^s}
    =\zeta(s)L(s,\chi_{-4})\quad(\Re s>1),
 \qquad G(t)=4 B(s)Z(s)/s,\quad s=1/2+it .
$$
The first equality with the product follows by the two-square
divisor formula. The unfactored series is the ideal zeta function
of the Gaussian integers. Its completion $\pi^{-s}\Gamma(s)Z(s)$
is invariant under $s\mapsto1-s$, of degree two and conductor four
in the convention above. Indeed for
$\Theta(y)=\sum_{n\ge1}r_2(n)e^{-\pi ny}+1$, Gaussian Poisson
summation gives $\Theta(y)=y^{-1}\Theta(1/y)$. Mellin integration
and splitting at one give
$$
 4\pi^{-s}\Gamma(s)Z(s)=
 \frac1{s-1}-\frac1s+
 \int_1^\infty(\Theta(y)-1)(y^s+y^{1-s})\frac{dy}y.
$$
This also proves the continuation and gives the exponential strip
bounds needed for the contour shifts below. The multiplier $B$
annihilates the area residue and has modulus bounded above and
below by positive constants on the critical line.

Set $F(u)=e^{-u/2}(LP(e^u)-L1)$, with $L1=\sum c_q/q$.
It vanishes far to the left and is integrable and bounded, by
$P(x)\ll x^{1/3+o(1)}$ at infinity. That bound follows from
[the truncated formula](torus-hardy-recovery.md#one-coefficient-at-a-time)
before filtering, at cutoff $x^{1/3}$. For $\Re s>1$ the Mellin
integral of $L(N-1)$ against $x^{-s}dx/x$ equals $4B(s)Z(s)/s$
by summing jumps. Since $L(N-1)=LP-L1$, analytic continuation
through $\Re s>1/3$ gives
$$
                 \int F(u)e^{-itu}\,du=G(t).                         \tag{1}
$$
The subtraction of $L1$ is necessary at the origin.

## The test

Fix a nonnegative even smooth $\theta$ supported on $[-2,2]$,
equal to one on $[-1,1]$, nonincreasing on the positive axis.
Put $\psi(v)=\mathbf1_{v>0}(\theta(v/2)-\theta(v))$ and
$g_T(t)=\psi(t/T)G(t)$. This positive-height multiplier is smooth
since the difference vanishes near zero.
For a center $x=r^2$, take powers of two
$$
    T_0=2^{\lceil\log_2 r\rceil},\qquad
    T_1=2^{\lceil(3/2)\log_2 r\rceil},\qquad T_0\le T<T_1 .
$$
Choose any measurable symmetric forbidden relation $E_{x,T}$
between real heights with the uniform bound
$$
             \sup_t |\{v:(t,v)\in E_{x,T}\}|
                         \le (T/r)r^{o(1)}                           \tag{2}
$$
on its section lengths. It may depend on the data. For example
delete the union of
$|80^a 2000^b t\pm 80^c 2000^d v|\le T/r$ through exponents
$0\le a,b,c,d\le\lceil\log r\rceil$. This includes the direct
$400^2$ relations since $80\cdot2000=400^2$. For this example
only those ratios near the actual band can contribute. No
identification of a spectral height with a lattice label is used.

Define a real signed pair reading
$$
  C_T(x)=\frac{1}{(2\pi)^2}
   \iint_{(t,v)\notin E_{x,T}}
        g_T(t)\overline{g_T(v)}\,e^{i(t-v)\log x}\,dt\,dv .
$$
Reality follows by interchanging the variables. For the
[adaptive blocks and their exceptional set](torus-hardy-exceptions.md)
$B\subset D$, $R=t_J$, **Hardy is equivalent to**
$$
 \boxed{
 \#\{j\in B:\max_{T_0\le T<T_1} C_T(x_j)>R^{-1+2\epsilon}\}
          \le R^\epsilon
 }                                                                  \tag{3}
$$
for every fixed $\epsilon>0$ and all sufficiently large dyadic
blocks. In the maximum $r=t_j$ and $T$ is dyadic. In particular
a uniform $C_T(x_j)\ll_\epsilon R^{-1+\epsilon}$ there would do.

## The two ends and the deletion error

Let $F_U$ be the inverse transform of $\theta(t/U)G(t)$.
It is convolution with $U K(Uu)$ where $K$ is a Schwartz
function of integral one. At $u=\log x$,
$$
   |F_{T_0}(u)|\ll r^{-1/2},\qquad
   |F(u)-F_{T_1}(u)|\ll r^{-1/2+o(1)}.                              \tag{4}
$$
For the first bound restrict the convolution to $|u-w|\le1$,
the other terms being rapidly decreasing. In the variable
$y=e^w$ its weight against $LP(y)-L1$ is
$T_0 K(T_0\log(x/y))y^{-3/2}$. Both the maximum and total
variation on $[x/e,ex]$ are $O(T_0 x^{-3/2})$ by scaling.
The $LP$ term therefore costs $O(T_0 x^{-3/4})$ by the
[unconditional first mean](../05-knowledge/results/cassidy_tournament_20261229/BLOCKS.md#an-unconditional-first-mean).
The constant term is $O(x^{-1/2})$. For the second bound use
$|F(u)-F(w)|\ll r^{-1+o(1)}(1+r^2|u-w|)$ on that interval.
Each dilation crosses $O(1+r^2|u-w|)$ integer shells, with
multiplicity $r^{o(1)}$. The change of normalization also fits
by boundedness of $F$. Integrate against the absolute kernel.

Write $A_T(u)=(2\pi)^{-1}\int g_T(t)e^{itu}dt$. The
critical-line mean square proved below gives
$\int |g_T|^2\ll T^{-1+o(1)}$. Therefore (2) and
$2|g_T(t)g_T(v)|\le |g_T(t)|^2+|g_T(v)|^2$ yield
$$
          C_T(x)=|A_T(\log x)|^2+O(r^{-1+o(1)}).                     \tag{5}
$$
Under Hardy we have $F(w)\ll_\eta r^{-1/2+\eta}$ within
one of $u$ for each $\eta>0$. The band convolution has bounded
kernel norm and negligible tails, so (3) follows with the counted
set eventually empty. Conversely, by conjugate symmetry and telescoping (4),
$$
 Y_j=2\sqrt{t_j}\Re\sum_{T_0\le T<T_1} A_T(\log x_j)+O(R^{o(1)}).
$$
If Hardy fails the [exceptional pair theorem, (4)](torus-hardy-pairs.md#moment-and-count-theorems)
gives at least $R^{\eta-o(1)}$ indices in $B$ with
$|Y_j|\ge R^\eta$ along arbitrarily late blocks, for some
$\eta>0$. One of the $O(\log R)$ terms at each such root has
size at least $R^{-1/2+\eta-o(1)}$. Use (5) and take
$\epsilon=\eta/2$ to contradict (3). This is a test on the same
exceptional roots, without averaging over the center of the block.

## Critical-line mean square with elementary loss

Here is a proof that $\int_T^{4T}|Z(1/2+it)|^2dt\ll_\epsilon
T^{1+\epsilon}$ for all $\epsilon>0$. Negative heights follow
by conjugation. For fixed small $\delta'>0$ put
$N=\lceil T^{1+\delta'}\rceil$. Shift
$$
 \frac{1}{2\pi i}\int_{(1)} Z(s+w) T^w e^{w^2}\frac{dw}w
$$
to $\Re w=-1$. The crossed poles at zero and $1-s$ have
residues $Z(s)$ and $O(e^{-T^2/2})$. Substitute $w\mapsto-w$
on the new line and use
$Z(z)=X(z)Z(1-z)$ with
$X(z)=\pi^{2z-1}\Gamma(1-z)/\Gamma(z)$.
Thus $Z(s)$ equals the sum of the first integral and
$$
 \frac{1}{2\pi i}\int_{(1)}
     X(s-w)Z(1-s+w) T^{-w}e^{w^2}\frac{dw}w
$$
up to the exponentially small error. In both expressions expand
the Dirichlet series. The tail $n>N$ is $O(T^{-10})$ after
moving its integral right to a large fixed $\Re w=b$. Indeed
on this line $|X(s-w)|\ll_b(1+|t-\Im w|)^{2b}$ by
[Stirling's expansion](https://dlmf.nist.gov/5.11#E1),
and the cost in either integral is
$O_{b,\nu}(T^b N^{1/2+\nu-b})$ for any small $\nu>0$.
Take $b$ large in terms of $\delta'$. On the finite sums move
to $\Re w=\nu$ with $0<\nu<1/4$. No gamma pole intervenes,
since $\Re(1-s+w)>0$. The integrated weight in either expression,
using the supremum over $T\le t\le4T$, is $O_\nu(T^\nu)$.
For fixed $\Im w$ each polynomial is of the form
$\sum_{n\le N}a_n n^{\pm it}$ with $|a_n|\ll_\nu n^{-1/2}$.
Its squared integral is $O_\nu((T+N\log(2N))\log(2N))$
by the Gram row sum, using
$|\log(m/n)|^{-1}\ll N/|m-n|$ off the diagonal. The triangle
inequality in $L^2$ and sufficiently small $\delta',\nu$
now prove the assertion. All contour shifts are justified by
Gaussian decay and the displayed theta integral or the
absolute series on the right.

## What a modulus-only argument forgets

A test with measurable phases illustrates the loss. Uniformly
for large $T$,
$$
               \int_{t>0}|g_T(t)|\,dt\gg 1.                        \tag{6}
$$
Indeed $\int_{t>0}\psi(t/T)Z(1/2+it)dt
=T\int_0^\infty\psi(v)dv+o(T)$. To verify this, truncate at
$N=\lceil T^{12}\rceil$ in the partial summation formula
$$
 4Z(s)=\sum_{n\le N}r_2(n)n^{-s}
       +\frac{\pi N^{1-s}}{s-1} -(P(N)-1)N^{-s}
       +s\int_N^\infty(P(y)-1)y^{-s-1}dy .
$$
The last two terms are $o(1)$ uniformly by the elementary
circle bound. Repeated integration by parts kills the pole
term and all $n\ge2$ in the finite sum, since the oscillations
have frequency $\log N$ and $\log n$ respectively and
$\sum_{n\le N}r_2(n)n^{-1/2}=O(\sqrt N)$. The coefficient
at one is four. The lower bound on $|B(s)|$ gives (6).

At any prescribed sequence of adaptive roots tending to infinity,
pass to a subsequence with disjoint bands at $T\asymp r^{5/4}$.
On each positive band choose a sign $\sigma(t)\in\{-1,1\}$
so that the real or imaginary projection of
$\sigma(t)g_T(t)e^{it\log x}$ has integral bounded below
by a fixed positive constant. One projection works by (6)
and $|z|\le |\Re z|+|\Im z|$. Thus the positive-height
band integral has modulus bounded below. By (5) the signed
pair reading for these data stays positive and bounded away
from zero even after any deletion satisfying (2).

Extend the sign evenly, taking it one elsewhere. Then
$\sigma(t)Z(1/2+it)$ has exactly the original magnitudes
and still satisfies conjugation and the pointwise reflected
functional equation on the line. This violates the
necessary positive-height bound deduced under Hardy at the
chosen roots. It is a comparison of critical-line
data alone. The altered values need not come from an analytic
function, a Dirichlet series or an Euler product. In particular
nothing here rules out using the full analytic structure in
a proof. It shows where a triangle inequality using only
absolute critical-line bounds, even a conjectural Lindelöf
bound, would lose the required cancellation.

## Sharp width at a prescribed band height

We can enlarge (2) substantially at a genuine peak. Put
$U=\sqrt r\,|A_T(\log x)|$, taking the **unmodified** band.
For any fixed $0<\kappa<2$, (3) is still equivalent to Hardy if
the section bound is
$$
               (T/r)r^{o(1)}(1+U)^{2-\kappa}.
$$
Indeed the error in (5) is now
$O(r^{-1+o(1)}(1+U)^{2-\kappa})$. Under Hardy this is still
subpower after multiplication by $r$. In the reverse direction
$U$ is power-sized at the witnessing band, so the new error is
$o(|A_T|^2)$.

The exponent two cannot be included uniformly over
data-dependent relations. For a fixed large constant $C$,
partition $[T,4T]$ into consecutive bins of length
$H=C(T/r)(1+U)^2$, shortening the last one. If $H\ge 3T$
one can remove the whole band. Otherwise subdivide each bin
by the six sectors of angular width $\pi/3$ containing the
phase of $g_T(t)x^{it}$. Ties can be settled at either endpoint
and zeros assigned arbitrarily. Delete pairs within each single
cell. This is symmetric, its sections have length at most $H$,
and the removed part is a sum of squared absolute integrals.
The modulus of each integral is at least $\cos(\pi/6)$ times
the integral of the absolute value. By Cauchy–Schwarz across
$O(T/H)$ cells and the unconditional lower bound (6), the deleted
contribution is at least $cH/T$ for an absolute $c>0$ depending
only on the fixed cutoff and dilations. Choose $C>1/c$.
Then the deleted contribution exceeds $|A_T|^2$, leaving
a nonpositive reading. This construction applies to the
actual critical-line function. Unlike the preceding phase
comparison it changes only the pair selection.
