# Cassidy's constant, the variance turn and the 25th return

**DEFINITION and PROVED transcendence.** A real number with initial
digits $80.03887\ldots$ does not specify a unique angle convention.
Use the [calibrated projection convention](../05-knowledge/results/cassidy_tournament_20261229/ANGLE.md)
for the name **Cassidy's constant**. The second convention below
explains how to obtain the literal prefix from geodesic turning
without rounding the input. Neither convention is forced by five
places. Both use the [Jacobi tournament](torus-jacobi-tower.md).

**PROVED.** The companion [Hardy grid](torus-hardy-grid.md) uses
the original infinite deficit $1-\rho$ and the two integer scales
80 and 2000. It gives an exact reduction of the pointwise question
and a joint limit theorem. **OPEN.** The uniform Hardy bound and
unconditional transcendence of the infinite analogue are left open.

## The named constant

Write $\rho$ for the infinite Jacobi value defined below.
Round it to eight decimal places, $a=49846957/50000000$.
A rotation of $\theta=\arccos a$ radians is assigned $a$ units,
so one full turn is
$$
 T=80C,\qquad C=\frac{\pi a}{40\arccos a}
      =1.000485868891794355639392936362\ldots .
$$
Here $T=80.03886951134354845115\ldots$ rounds to $80.03887$.
The direct unrounded $2\pi\rho/\arccos\rho$ gives
$80.03886358884690893095\ldots$. This distinction is visible
in the last place being discussed.

For completeness, $e^{i\theta}=a+i\sqrt{1-a^2}$ is algebraic.
If $\theta/\pi$ were rational, $2a$ would be a rational algebraic
integer and hence an integer. If it were algebraic irrational,
[Gel'fond–Schneider](https://encyclopediaofmath.org/wiki/Gel%27fond-Schneider_method)
would make $(-1)^{\theta/\pi}=e^{i\theta}$ transcendental for
the logarithm $i\pi$. Thus $\theta/\pi$, and therefore $C$,
are transcendental. The calibration is essential to this argument.

## From two arcs to a variance

For odd $n\ge5$ use Jacobi symbols to form the switches
$a=[(3/n)\ne1]$, $b=[(-3/n)\ne1]$. Start with the increasing
tournament on $0,1,2,3$. Reverse $02$ for $a$ and $13$ for $b$.
The count of ordered cycles starting at 0 and using all four
vertices once is $ab$. Such a cycle must be $0,3,1,2,0$.
Thus the observer detects the simultaneous switch. It loses the
distinction between the other three boards. With $k=n-2$ the
selected exponents are
$$
 \mathcal J=\{k\ge3:k\equiv1\bmod6\ \text{or}\ k\equiv3\bmod12\}.
$$
This uses the period-12 choice in the earlier note. In particular
$k=1$ is excluded, even though it passes the unrestricted residue test.

Let
$$
 r_m(x)=\frac{4\sum_{k\in\mathcal J,\ k\le m} x^k/k!}
                   {\sum_{0\le k\le m}x^k/k!},
 \qquad r=r_{80}(\pi),\qquad v=r(1-r).
$$
For $x>0$ this ratio is four times the probability of selection for
a Poisson variable of mean $x$ conditioned to be at most $m$.
At the specified point $0<r<1$. Use $v$ as the variance of a
**new** Bernoulli variable of parameter $r$. The underlying selection
probability itself is $r/4$.

Define a separate **variance normalization** and its turn by
$$
 \boxed{C_+=\frac{2\pi}{2\pi-v},\qquad
             \Theta_{\rm var}=80C_+.}
$$

| One full turn | Numerical measure |
|---|---:|
| Radians | $2\pi$ |
| Degrees | $360$ |
| Variance units | $80.038871675959679336066344851783326022878029001\ldots$ |

The value is
$C_+=1.000485895949495991700829310647291575285975362\ldots$.
An angle of $t$ radians measures $40C_+ t/\pi$ variance
units. In particular adding angles respects the conversion.

**Proof of transcendence.** In the defining fraction replace
$\pi$ everywhere by $x$. The result is a rational function
$C(x)\in\mathbb Q(x)$ and
$$
 r_{80}(x)=\tfrac23 x^3+O(x^4),\qquad
 C(x)=1+\tfrac13x^2+O(x^3).
$$
Hence $C$ is nonconstant. If $C(\pi)$ were algebraic, clearing
denominators would exhibit a nonzero polynomial over the algebraic
numbers vanishing at $\pi$, contradicting
[Lindemann's theorem, §12.4](https://pages.uoregon.edu/koch/Galois.pdf#page=100).
The same argument applies at any finite cutoff $m\ge3$ with the
fraction defined. It also proves transcendence of $80C_+$.

## Why total turning gives this normalization

Use curvature $K=+1,0,-1$ and in each space choose a geodesic disk
of area $v$ in curvature-radius units. Write $s$ for distance
from the center and $S_K(s)$ for $\sin s,s,\sinh s$ respectively.
The polar metric $ds^2+S_K(s)^2 d\phi^2$ gives boundary length
$2\pi S_K(s)$ and inward geodesic curvature $S'_K(s)/S_K(s)$.
This follows by differentiating the unit tangent
$S_K(s)^{-1}\partial_\phi$ along the circle.
Since $S_K''=-KS_K$, its total geodesic turning is
$$
 G_K=2\pi S'_K(s)=2\pi-Kv .
$$
Adopt $G_K/80$ radians as one unit in the corresponding chart.
A full angular turn still has $2\pi$ radians. Its count in those
units is $80C_K$ with
$$
 C_K=\frac{2\pi}{G_K},\qquad
  \tfrac12(C_+^{-1}+C_-^{-1})=C_0^{-1}=1 .
$$
In the spherical chart the count is $80C_+$, in the plane
it is 80, and in the hyperbolic chart it is
$79.96116606254614428229\ldots$. The ambient angle, integrated
boundary curvature and numerical unit are distinct.

There is also an exponential coordinate. Put $w=v/(2\pi)$ and
$\eta=\operatorname{arctanh}(w)$. Then
$$
 C_\pm=e^{\pm\eta}\cosh\eta,\qquad
 \frac{C_+}{C_-}=e^{2\eta},\qquad
 w(\eta+\xi)=\frac{w(\eta)+w(\xi)}{1+w(\eta)w(\xi)}
$$
where $w(t)=\tanh t$. Thus adding these parameters multiplies
the curvature ratios. The operation differs from adding disk areas.

## A finite definition with a controlled infinite comparison

The infinite value is
$\rho=4e^{-\pi}\sum_{k\in\mathcal J}\pi^k/k!$
since the sine background vanishes. With $N$ Poisson of mean
$\pi$, conditioning gives
$$
 |r-\rho|\le4\Pr(N>80)
 \le\frac{4(22/7)^{81}}{23\cdot81!(1-22/(7\cdot82))}
 <6\cdot10^{-82}.
$$
Here $e^\pi>23$ by summing through degree 12. On $[0,1]$ the
absolute derivative of $80/(1-y(1-y)/(2\pi))$ is less than 16.
The discrepancy between the two turn conventions is below
$10^{-80}$. This explains the cutoff choice without inferring
anything about the arithmetic nature of a limit from decimal
agreement.

**CONDITIONAL.** Assuming
[Schanuel's conjecture](https://mathworld.wolfram.com/SchanuelsConjecture.html),
the infinite version is transcendental even over
$\overline{\mathbb Q}(\pi)$. Apply it to
$i\pi/2,\pi/2,\sqrt3\pi/2,i\sqrt3\pi/2$, independent over
$\mathbb Q$. The first exponential is $i$. Consequently
$\pi,u=e^{\pi/2},v_1=e^{\sqrt3\pi/2},z=e^{i\sqrt3\pi/2}$
must be algebraically independent. The
[exact root filter](torus-jacobi-tower.md#the-exact-expression)
expresses $\rho$ as a Laurent polynomial in the last three with
coefficients in $\overline{\mathbb Q}(\pi)$ and nonzero coefficient
$u^{-2}(u+u^{-1})/(i\sqrt3)$ at $z$. Thus $\rho$ is transcendental
over this field, as is its nonconstant rational turn function.

## The same last consecutive return

For either full turn $T$ define $W(t)=\exp(2\pi i t/T)$.
Addition gives $W(s+t)=W(s)W(t)$. A step of 80 acts by
$W(80)=W(-(T-80))$. Accept an integer $j$ when
$1-\Re W(80j)\le 1-\rho$.

In fact the first failure is 26 for **every** $T$ in
$[80.03886,80.03888]$. Up to $j=26$, $j(T-80)<T/2$ and
acceptance is equivalent to $j(T-80)\le T\arccos(\rho)/(2\pi)$.
The [intervals for the original projection](../05-knowledge/results/cassidy_tournament_20261229/angle.out)
give $80.03886<2\pi\rho/\arccos\rho<80.03887$.
The threshold therefore lies between .996 and .998, whereas
$25\cdot.03888=.972$ and $26\cdot.03886=1.01036$.
The last consecutive accepted step is $25\cdot80=2000$.
The [grid argument](torus-hardy-grid.md) uses all later returns,
including those after the initial run.

## Two close turns, different return sets

**PROVED with FINITE-EXACT inputs.** Let $T_1=80C,T_2=80C_+$
and $\beta_i=1-80/T_i$. Put $u=\arccos(\rho)/(2\pi)$ and $p=2u$.
Rotation $i$ accepts index $j$ precisely when
$\|j\beta_i\|_{\mathbb R/\mathbb Z}\le u$. Each has limiting
acceptance density
$$
                       p=0.024911376669993952655264\ldots .
$$
The first disagreement is at $j=6203$, accepted only by the
projection convention. The limiting **disagreement** density lies in
$$
                     (0.04858159995,\ 0.04858159998).
$$
Thus the two rules agree at the 25th return yet the conditional
probability of passing the second given the first is within
$1.4\cdot10^{-10}$ of $p$ in limiting frequency.

Here is the quantitative arithmetic step. There is no nonzero
integer relation $r\beta_1+s\beta_2\in\mathbb Z$ with
$|rs|\le W=10^{11}$. Both coefficients must be nonzero by
irrationality. The smaller absolute coefficient is at most
$H=316228$. In the order $(z,w)$ of the two frequencies which
puts that smaller coefficient on $w$, use the certificate

| $z$ | $q$ | $\|qz\|$ | $\min_{1\le h\le H}h\|hqw\|$ |
|---|---:|---:|---:|
| $\beta_1$ | 90711621345935 | $<10^{-14}$ | $>.003$ |
| $\beta_2$ | 30858073592295 | $<10^{-14}$ | $>.003$ |

The multipliers are denominators of close rational approximations.
For the last column the replay uses the exact rational center from
30 truncated turn digits, scans integer residues and subtracts
$H^2q\cdot10^{-31}$ for the uncertainty in $w$. It also handles
the first column of bounds by outward rounding. Multiplying a
putative relation by $q$ with smaller absolute coefficient $h$
gives $h\|hqw\|\le W\|qz\|<.001$, a contradiction.

The two-dimensional rotation is uniformly distributed in its
closed orbit subgroup, by the geometric sum on characters.
The boundary of each acceptance arc has measure zero there since
each marginal is uniform. The nonzero relations, if any, form
the integer multiples of a single pair $(r,s)$, since independent
relations would force rational frequencies. Use the Fourier
coefficients of the arc, bounded by $1/(\pi |k|)$ for $k\ne0$.
The difference of the intersection density from $p^2$ is at most
$$
 \sum_{n\ne0}\frac{1}{\pi^2 n^2|rs|}<\frac{1}{3W}.
$$
One may first use Fejér polynomials of the arc indicator, bounded
between zero and one, then pass to the limit by dominated
convergence. With no relations the difference is zero.
The disagreement density therefore differs from $2p(1-p)$ by at
most $2/(3W)$. This reasoning does not assume algebraic
independence of the two constants.


## From the first four primes to the two dilations

Use the [Gaussian and split matrix conventions](torus-circle-burnside.md#1-two-matrices-and-the-eighth-turn).
The first four primes give
$$
 80=3^4-1=2^4\cdot5,\qquad
 25=\frac{7^2+1}{2}=5^2,\qquad
 i\frac{7+i}{1+i}=3+4i=(2+i)^2 .
$$
The Gaussian integers $4(2+i)$ and $4(2+i)^3$ have norms 80 and
2000. Their ideals are nested with relative index 25. Multiplying
by $3+4i$ rotates and dilates lengths by 5. The disk shell counts
are $r_2(80)=8$, $r_2(2000)=16$ and the divisor counts are
$\tau(80)=10$, $\tau(2000)=20$. Indeed at $2^4 5^a$ the counts
are $4(a+1)$ and $5(a+1)$ by distributing the split prime between
its two conjugates, or counting ordinary divisors. The dilation
alone reaches only half the new shell. Doubling here uses the
change $a=1\to3$ and does not recur at every $+2$.

The key scale identity is
$$
                  80\cdot2000=20^4.
$$
It closes a two-step dilation on the grid with uniform addition
in $X^{3/4}$. See [the analytic argument](torus-hardy-grid.md).

Run `python3 -B 04-computation/experiments/torus_cassidy_constant.py`
from the repository root. The [replay](../04-computation/experiments/torus_cassidy_constant.py)
uses rational interval arithmetic and checks both grid counts against
elementary enumerations. Its [output](../04-computation/experiments/torus_cassidy_constant.txt)
records truncated decimals and exact integer tests.
