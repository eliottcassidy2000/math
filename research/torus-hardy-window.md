# Local recovery from shared four-count readings alone

**PROVED with the truncated circle formula.** Fix a center $t_*\asymp R$
anywhere, including at an exceptional root. In the
[recovery theorem](torus-hardy-recovery.md) one can replace a whole
dyadic block by a **one-sided radius window of width $R^{1/6}$**,
retaining the range $m\le R^{1/3-\epsilon}$. Only nearby signed
four-count readings on [adaptive shared returns](torus-hardy-exceptions.md)
are needed. Even the center and its immediate neighborhood may be
omitted. The sample is selected by angle. A quantitative version
below allows large readings throughout the window to be erased.
The upper bound on the signed sum at the center remains **OPEN**.

## Statement and interpolation

Put $t_i=(\delta i)^{2/3}$, $\delta=1-\rho$, and write
$$
   Y_i=t_i^{-1/2}\sum_{q\in Q}\frac{\epsilon_q}{q}N(qt_i^2),
  \qquad b(n)=\sum_{q\in Q}\epsilon_q r_2(n/q)
$$
for $Q=(1,80,2000,160000)$ with signs $(1,-1,-1,1)$ in that
order and zero on nonintegral arguments. Take
$R^{1/6}\le H\le R$ and indices $i$ in the interval $I$ cut out by
$t_*+H/2\le t_i\le t_*+H$. Then $|I|\asymp H\sqrt R$.
Let $D$ consist of the adaptive shared indices on each dyadic block
meeting this interval, allowing a buffer on both sides. For each $i$
take the closest $i-a,i+b$ in $D$ with $a,b\ge0$. Set
$$
   \mathcal I Y(i)=
   \frac{b}{a+b}Y_{i-a}+\frac{a}{a+b}Y_{i+b}
$$
using $Y_i$ at a selected index. The offsets are $R^{o(1)}$ uniformly,
including at block boundaries. Only a bounded number of blocks
are involved. Write $e(t)=\exp(2\pi i t)$.

**Claim.** Uniformly for integers $1\le m\le R^{1/3}$,
$$
 \boxed{\displaystyle
  2\pi e(3/8)\mathbb E_{i\in I}\mathcal I Y(i)e(-\sqrt m\,t_i)
   = b(m)m^{-3/4}
      +O\left(R^{o(1)}
          \left(R^{-1/4}+\frac{m^{-1/4}}{H}\right)\right).}            \tag{1}
$$
Thus multiplying by $m^{3/4}$ and rounding the real part works through
$R^{1/3-\epsilon}$ for every fixed $\epsilon>0$. Invert the two
dilation differences by summing $b(m/(80^a2000^b))$ over the
divisors of that form. This recovers the actual integers $r_2(m)$.

The key issue is aliasing. On a short interval a high frequency
can have derivative close to an integer throughout the samples.
The ordinary second derivative estimate alone is too costly.
We count the near integers **over the shell labels** before
estimating the oscillation in the index.

## Low frequencies

Put $K=\lfloor R^{3/2}\rfloor$ and $N_0=\lceil R^{1/2}\rceil$.
Insert [(2) of the block proof](torus-hardy-recovery.md#one-coefficient-at-a-time)
at every neighboring index. This is the cosine expansion through
$K$ with uniform error $O(R^{-1/4+o(1)})$ by
[Popov (1.5)–(1.8)](https://doi.org/10.1070/IM8341).
Since the interpolation weights are convex, the same error holds
after interpolation. For $n<N_0$, the second derivative in $i$ of
$e(\pm\sqrt n\,t_i)$ is $O(n/R)$ since
$t'_i\asymp R^{-1/2}$ and $|t''_i|\asymp R^{-2}$.
Linear interpolation therefore costs in total
$$
          \ll R^{-1+o(1)}\sum_{n<N_0} n^{1/4}
             \ll R^{-3/8+o(1)}.
$$
On this part use the complete interval. For
$h=\pm\sqrt n-\sqrt m\ne0$ the monotone derivative of $h t_i$
has size $\asymp |h|/\sqrt R=o(1)$, so the first derivative bound
after division by $|I|$ is $O(1/(H|h|))$. The only zero term
is the positive frequency at $n=m$ with the stated coefficient.
For $n<m/2$, $m/2\le n\le 2m$ excluding $m$, and $n>2m$ use
respectively $|\sqrt n-\sqrt m|^{-1}\ll
m^{-1/2},\sqrt m/|n-m|,n^{-1/2}$. It follows that
$$
    \sum_{\substack{n<N_0\\ n\ne m}}\frac{n^{-3/4}}{|\sqrt n-\sqrt m|}
       \ll m^{-1/4}\log(2m).
$$
The sum frequencies, including equality, fit the same bound.

## The cost of the mask

For a fixed offset pattern the interpolation coefficients as functions
of $i$ can be expanded into terms $c e(vi)\mathbf1_{i\in I'}$ with
$I'$ an interval, with total absolute coefficients $R^{o(1)}$ over
all patterns. First partition $I$ at block boundaries shifted by all
possible offsets. This costs $R^{o(1)}$ intervals.
For a fixed offset, the two angular tests at each of the prescribed
depths cut each coordinate of $i\omega$ at
$O(8000^L)$ endpoints where $L\ll\sqrt{\log R}$. Insert the
endpoints for **all** relevant offsets. On each product cell of the
two resulting circle partitions the nearest offsets are constant.
Include endpoint singletons if necessary. There are $R^{o(1)}$
cells in total. Use the [interval and character expansion](torus-hardy-shared-chain.md#selecting-a-shrinking-union-of-angular-intervals)
on each cell. This avoids a product of Fourier costs over
all the missing sites.

## Summing the aliases

On a dyadic band $N\le n<2N$ between $N_0$ and $K$, possibly
truncated, it suffices to estimate for a fixed $|a|\le R^{o(1)}$,
linear twist $v$ and subinterval $I'\subset I$ the sum
$$
 \sum_n n^{-3/4}
     \frac1{|I|}\left|\sum_{i\in I'}e(f_n(i))\right|,
 \qquad f_n(i)=\pm\sqrt n\,t_{i+a}-\sqrt m\,t_i+vi.
$$
The suppressed coefficient factor and all mask costs are $R^{o(1)}$.
Here $\sqrt n\gg R^{1/12}\sqrt m$, so the second derivative has
constant sign and size $\asymp\sqrt N/R^2$. At the left endpoint
of $I$ put $u_n=f'_n(\inf I)$. These values are monotone in $n$,
with spacing $\asymp 1/\sqrt{NR}$. Their range has length
$O(A)$, $A=\sqrt{N/R}$. The variation in $i$ of each derivative
is bounded by $B=C H\sqrt N/R^{3/2}$ for a fixed large $C$.

Call a label close if $\|u_n\|_{\mathbb R/\mathbb Z}\le
2B+1/\sqrt{NR}$. There are at most
$$
           O\big((1+A)(1+HN/R)\big)
$$
such labels by the spacing and $B\ll A$. This bound still works
if every label is close. The second derivative estimate and the
trivial bound give a normalized cost per close label of
$$
       \ll N^{1/4}/R+\min(1,\sqrt R/(H N^{1/4})).
$$
Summing the first term even over all labels costs
$O(\sqrt N/R)$. For the other term the constant part in
$1+HN/R$ costs $O((1+A)N^{-3/4})$ and the rest costs
$O((1+A)/\sqrt R)$, including the weights.
All are $O(R^{-1/4})$ on $R^{1/2}\le N\le R^{3/2}$.

At every other label the derivative stays away from integers
by at least $\|u_n\|/2$. By the first derivative estimate the
normalized bound is $O((H\sqrt R\|u_n\|)^{-1})$. Summing the
reciprocal distances at the above spacing, with the closest
spacing already discarded, gives total weighted cost
$$
    \ll\frac{(1+A)N^{-1/4}\log R}{H}
     \ll R^{-1/8}H^{-1}\log R .
$$
This is $O(R^{-1/4})$ in our window range. Summing the bands
completes the proof of (1).

## Erasing all larger readings, including secondary peaks

Keep the same indices and weights but insert zero in place of
every selected reading of absolute size above $U\ge1$. Set
$b_* =871936/94971$. The additional absolute error in (1) is
$$
              \ll R^{o(1)}\big(H^{-1}U^{-1}+U^{-1-b_*}\big).         \tag{2}
$$
Indeed the number of full grid sites within the enlarged window
with absolute value $\ge u$ is
$$
          \ll R^{1/2+o(1)}u^{-2}(1+H u^{-b_*}).                     \tag{3}
$$
To see the localization in (3), in the
[peak proof](torus-hardy-peaks.md#how-the-square-root-phases-enter)
put $X=R^2$. Each dilated squared-radius interval now has length
$O(RH)$. The subdivision at the absorption step therefore costs
$O(R^{o(1)}(1+H u^{-b_*}))$ in place of
$O(R^{o(1)}(1+R u^{-b_*}))$. The spacing, dyadic assignment and
return from separated sites to the grid are unchanged. The buffer
of $R^{o(1)}$ additional indices at the edges fits this same
interval estimate. Sum (3) over dyadic heights with a factor
$2u$, divide by $|I|\asymp H\sqrt R$, and note that each selected
value enters at most $R^{o(1)}$ interpolations. This proves (2).

In particular take $H=R^{1/4}$ and $U=R^{1/40}$. Since
$b_*>9$, (2) is $O(R^{-1/4+o(1)})$. The full range
$m\le R^{1/3-\epsilon}$ still rounds correctly **with no readings
larger than $R^{1/40}$ used**. Even the classical choice $b_*=9$
suffices after the fixed margin $\epsilon$. For arbitrary fixed
$0<\eta<1/40$, $H=R^{1/4}$ and $U=R^\eta$ retain at least
$m\le R^{(40/3)\eta-\epsilon}$ by the same bound.

## Taking the full band from a polynomially larger radius

Fix $\gamma>0$ and center the procedure at
$t_{8000^s j}=400^s t_j$ for $t_j\asymp R$ with
$s=\lceil(2+\gamma)\log_{400}R\rceil$.
The new radius $T=400^sR\asymp R^{3+\gamma}$ makes (1) at
$H=T^{1/6}$ sufficient for every $m\le 2R$, by taking a small
fixed margin in the exponent. One can instead take $H=T^{1/4}$
and erase readings larger than $T^{1/40}$. Both procedures
recover all coefficients for the pointwise truncation at order
$R$. The center itself need not meet either angular test.
A [more distant construction](torus-hardy-descendant.md) permits
a subpower threshold and estimates the norm cost of synthesizing
the exceptional reading from the small ones.

## Why the same-root local law does not bound peaks

In a window of width $H=R^{1/6}$ arbitrary changes of size at
most $R^\alpha$ at $G$ selected sites cost at most
$R^{o(1)}G R^\alpha/(H\sqrt R)$ in (1). In particular
$G\le R^{\alpha+o(1)}$ sites have negligible effect after
integer rounding at every $m\le R^{1/3-\epsilon}$ if
$\alpha<5/24$. This includes the minimum persistence length
arising from an error of height $R^\alpha$ in the
[exceptional chain test](torus-hardy-exceptions.md).
These are sensitivity estimates on the data. They do not
construct another consistent disk. The signed recombination
of the recovered integers is an additional condition.
