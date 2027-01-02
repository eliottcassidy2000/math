# Four differences in the actual disk band

**PROVED with the analytic inputs below.** Let $F=t\sqrt M$,
$t\ge\max(1,M)$, $M\ge1/2$, and use the smooth disk band
$$
 S_M(t)=\sum_{k\ge1} r_2(k) k^{-3/4}\phi(k/M)e(t\sqrt k),
 \qquad e(x)=\exp(2\pi i x),
$$
with a fixed smooth cutoff supported on $[1/2,2]$. Then
$$
             \boxed{\quad |S_M(t)|\ll_\epsilon
                       (1+F)^{162/1603+\epsilon}.\quad}             \tag{1}
$$
Thus the limsup for the [single growing integral](torus-hardy-synchronized.md#a-single-growing-order-is-enough)
is at most $162/1603=0.10106051\ldots$, down from
$27/262=0.10305343\ldots$. The zero bound is **OPEN**.
The concurrent [longer-divisor bound](../05-knowledge/results/cassidy_bias_20261231/CAP.md)
gives $189/1861=0.10155830\ldots$ in the same variable.
This is an improvement in the variable $F$. There is no
improvement here to the published pointwise circle estimate in
the radius alone.

The argument uses the factorization of $r_2$, two differences in
the longer divisor and two differences in the plane of both
divisors. The determinant can have double zeros. The proof
averages over the direction of the last difference and counts
the zero frequency separately. It makes no assertion of uniform
nondegeneracy of the Hessian. For background on the domain and
degeneracy issues with two-variable differencing see
[Liu, introduction and Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/82344#page=1).
We prove the two-variable estimate needed here directly.

## Locating the narrow range

Write $M=F^m$, $\alpha=162/1603$ and $d=m/4-\alpha$.
Assume $F$ large. For $d\le0$ the absolute sum is enough by the
area estimate. For $m\ge710/1603$ use
[Huxley's discrepancy bound](https://doi.org/10.1112/S0024611503014485)
and the [smooth convolution formula](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs).
These give $|S_M(t)|\ll_\epsilon t^{27/208+\epsilon}$ uniformly
since $M\le t$. The convolution uses the fixed band profile and
works for real $M$ just as for dyadic $M$. At the boundary
$(27/208)(1-m/2)=\alpha$.

Use $r_2(k)=4\sum_{ab=k}\chi_{-4}(a)$. Insert a smooth dyadic
partition separately on the two positive divisors and label their
lengths $A\le B$, so $AB\asymp M$. There are $O(\log(2M))$
pieces. The longer length has the form $B=\sqrt M F^u$ with
$u\ge0$ up to bounded factors, which we absorb throughout.
After extracting $M^{-3/4}$ the smooth amplitude on normalized
coordinates has bounded derivatives of every fixed order.
The character can be on either coordinate. We seek a bound
$O_\epsilon(F^\epsilon D^{-1})$ for the sum divided by $AB$,
where $D=F^d$.

Summing in the longer variable alone gives the two normalized
estimates
$$
       F^\epsilon\min\{ F^{1/100} B^{-23/300},
                         F^{1/56} B^{-31/280}\} .                    \tag{2}
$$
Here and below bounds can include a fixed implied constant.
Indeed use [Heath-Brown, Theorem 3, formulas (5)–(6)](https://arxiv.org/pdf/1601.04493#page=4)
at $k=6,5$ respectively. At fixed shorter divisor the phase
and its derivatives of orders $j\ge3$ have sizes comparable to
$F$ and $F B^{-j}$ with constants allowed to depend on $j$.
This persists on each progression modulo 4 after rescaling
the length. The theorem allows subintervals, $F\gg B$, and
partial summation absorbs the smooth weight. The first bound
suffices for $m\le43/100$ and the second for $u\ge57d/20$
in the remaining range. Hence we need only
$$
      43/100\le m\le710/1603,\qquad 0\le u\le 57d/20.               \tag{3}
$$

## The four steps

Work on fixed residue classes modulo 4 in both coordinates.
For shifts in a box of side lengths $H_i$ in the chosen axes,
van der Corput's inequality bounds the squared normalized sum
by a constant times
$$
   (\prod_i H_i)^{-1}
        +\frac{1}{\prod_i H_i}\sum_{\mathbf h\ne0}
                  |\text{normalized shifted correlation}|.
$$
This follows by averaging translates, applying Cauchy–Schwarz
on the enlarged support and expanding. Use multiples of 4 and
round lengths within fixed factors. If only one axis is used,
the product has just one factor.

Here are the lengths, in order.

| Step | Shorter coordinate | Longer coordinate | Upper bound for normalized shift length |
|---|---:|---:|---:|
| 1 | unchanged | $D^2$ | $D^2/B$ |
| 2 | unchanged | $D^4$ | $D^4/B$ |
| 3 | $D^4 F^{-u}$ | $D^4 F^u$ | $O(D^4/\sqrt M)$ |
| 4 | $D^8 F^{-u}$ | $D^8 F^u$ | $O(D^8/\sqrt M)$ |

The shift volumes are $D^2,D^4,D^8,D^{16}$. Every nontrivial
side tends to infinity by (3). The diagonal terms therefore fit
the desired bound at every step. By successive Cauchy–Schwarz,
it remains to bound the average absolute normalized terminal
sum by $F^\epsilon D^{-16}$ over the four nonzero shifts.

Put $x=a/A$, $y=b/B$ in shorter-then-longer order. Center the
four differences by half the sum of the shifts. This translates
the summation lattice. Scale the last two shifts by $A,B$
on their respective axes and let their directions be $(a_i,b_i)$,
$i=3,4$, of Euclidean norm one. Let $\rho_i$ be each nonzero
shift's normalized length divided by the corresponding upper
scale in the last column, using fixed constants so $\rho_i\le1$.
Write, with $W>0$,
$$
 W_0=F D^{18}/(B^2 M)=F^w,\qquad w=1-2m-2u+18d,\qquad
 W\asymp W_0\prod_{i=1}^4\rho_i.
$$
The coefficient of the centered mixed derivative is a fixed
nonzero multiple of $W$, with bounded changes from dyadic
lengths. The centered phase is, up to sign and constant normalization,
$$
 W H(x,y),\qquad
 H=y^{-3} f(x/y),\quad f(v)=v^{-3/2}P(v),\quad
 P(v)=a_3a_4+3(a_3b_4+b_3a_4)v-15 b_3b_4v^2 .                    \tag{4}
$$
Indeed apply $\partial_y^2$ then the two directional derivatives
to $\sqrt{xy}$, giving (4) divided by 16. The directions of the
first two shifts change only an overall sign. The exact phase is
the average of this derivative over the centered shift segments,
times the lengths. Its difference from the center value, including
any fixed number of scaled derivatives, is
$O(W_0 D^{16}/M)=O(1)$ by $34d\le3m-1$. The linear error cancels
by centering. Put the exponential of this bounded smooth error
in the amplitude. Supports remain in a fixed compact subrectangle
of the positive quadrant. The argument to follow allows any
translated lattice of the stated spacings.

## Angular sublevels

On any fixed compact positive interval of $v$ the following hold
uniformly in the two unit directions.

1. The Hessian of $H$ has at least one entry bounded away from
   zero at every point of the scaled support. Write
   $\det H''=y^{-10}v^{-5}Q(v)$, where
   $Q(v)=v^5(12ff''-16(f')^2)$. For $0<\eta\le1$,
   $$
              |\{v: |Q(v)|\le\eta\}|\ll\sqrt\eta.                  \tag{5}
   $$
2. Averaging the same length over the angle of direction 4
   gives $O(\eta)$, with a possible harmless logarithmic loss.
   The length as a function of that angle has total variation
   $O(\sqrt\eta)$.
3. The set of directions 4 for which $f,f'$ can both have
   magnitude $\le C\eta$ somewhere in the compact interval has
   angular length $O_C(\eta)$ and boundedly many covering arcs
   of that total length.

For the first assertion, the coefficients of $P$ have norm
bounded below, since before the nonzero multipliers they are
the coefficients of a product of two nonzero linear forms.
Rank zero would imply $f=f'=f''=0$ by homogeneity, impossible
for this quadratic. A zero of $Q$ at $f=0$ requires a double
zero of $f$, and then $12ff''-16(f')^2$ has a nonzero quadratic
term. At $f\ne0$ a triple zero of $Q$ would force
$(f^{-1/3})''$ to vanish through order two, using the real
cube root. At $v=v_0(1+s)$ the Taylor polynomial of $P$ through
order four would therefore match a nonzero constant times
$(1+s)^{3/2}(1+z s)^{-3}$ for some real $z$. The coefficients
of $s^3,s^4$ multiplied by 16 and 128 would both vanish, but
$$
 -1-18z+144z^2-160z^3,\qquad
 3+24z+288z^2-1920z^3+1920z^4
$$
are coprime over the rationals. Thus $|Q|+|Q'|+|Q''|$ has a
strict uniform lower bound by compactness. Splitting at fixed
derivative thresholds and applying the first or second derivative
sublevel estimate proves (5). All interval counts are bounded
by the degrees.

For the average, $Q$ at fixed $v$ is a binary quadratic in
$(a_4,b_4)$. Its discriminant is
$$
 6480 v^2 (a_3+b_3 v)
 (a_3^3-25a_3^2 b_3v+175 a_3 b_3^2 v^2+105 b_3^3 v^3).            \tag{6}
$$
This follows by substituting (4). The two factors, viewed as
polynomials of $a_3/(b_3v)$, have only simple zeros and no common
zero. At $a_3 b_3=0$ the discriminant stays away from zero on the
compact interval. Hence its absolute inverse square root is
uniformly integrable in $v$. A binary quadratic of discriminant
$\Delta\ne0$ is of magnitude $\le\eta$ on arcs of total length
$O(\eta/\sqrt{|\Delta|})$. For example on bounded slope charts
complete the square and measure the interval between the level
roots, with the same bound for a linear polynomial. Equivalently
diagonalize on the unit circle and use the density of $\sin^2$.
Integrating proves the asserted average.

For the variation, use bounded slope charts on the circle.
The endpoints of the intervals in (5) are fixed endpoints or
ordered real roots of polynomials of bounded degree in $v$
and the slope, after clearing the positive direction denominator.
There are uniformly boundedly many intervals of monotonicity
for those endpoints. Indeed factor the level polynomials into
distinct irreducible factors, split at leading-coefficient
zeros, intersections, vertical tangencies, and zeros of the
slope derivative of each moving root. Resultants give bounded
counts, with constant branches treated separately. For each
length one needs the variation of a **difference** of endpoints.
The same argument applies to its polynomial obtained by eliminating
$v$ between the two endpoint equations at $v$ and $v+\text{length}$.
This is a nonzero polynomial since there are only finitely many
root differences at generic slope. Each interval length is at
most $O(\sqrt\eta)$, so summing the boundedly many variations
and jumps proves the claim.

Finally small $f,f'$ imply small $P,P'$. By compactness all
four direction coordinates are then bounded away from zero for
small $\eta$, since a double root at a positive finite $v$
is impossible if any coordinate vanishes. The discriminant of
$P$ must be $O(\eta)$ by $P'^2-2PP''=\operatorname{disc}(P)$.
In slope coordinates $h=a_3/b_3,\ k=a_4/b_4$ the relevant
quadratic is $9(h+k)^2+60hk$, which has distinct roots in $k$
for each such $h$. This proves assertion 3.

## Counting stationary frequencies

Fix a terminal sum with phase $W H$ and smooth amplitude as above,
normalized by the lattice density up to fixed factors. Work first
at $W\ge 2$. Cover the compact support by boundedly many small
smooth patches. If both pure second derivatives are small then the
determinant is bounded away from zero. Two-dimensional Poisson
summation and stationary phase on that patch cost
$$
       \ll W^{-1}(1+W/A)(1+W/B).
$$
Indeed the scaled gradient is uniformly invertible locally,
the relevant dual frequencies lie in a box of these side counts,
and each integral is $O(W^{-1})$. Outside a fixed enlargement
integrate by parts to arbitrary order. Uniformity follows by
enlarging each patch slightly before applying stationary phase.

Otherwise write $x$ for a coordinate with $|H_{xx}|\gg1$ on
the enlarged patch, and let $L,J$ denote the corresponding and
other lattice lengths ($A/4,B/4$ in either order). Swapping the
variables changes the angular coordinate by inversion on a compact
positive interval, so (5)–(6) and their measure consequences can
always be applied in the original coordinate. In the swapped
coordinates use the angular profile $v^{-3}f(1/v)$ in place of
$f(v)$. The lattice step 4 is absorbed in $L,J$.

Poisson summation in $x$ uses integers $|k|\ll W/L$ including
zero. Apart from an error $O(W^{-1}(1+W/L))$, the answer is a
sum of terms of the form
$$
    W^{-1/2}\frac1J\sum_y V_k(y)
              e\big(W H(x_k(y),y)-k L x_k(y)\big),\qquad
                 H_x(x_k(y),y)=k L/W .                             \tag{7}
$$
The $y$ points have spacing $1/J$. Constant factors of modulus
one from translating the lattice have been suppressed. The
amplitudes have uniformly bounded size and variation. These
facts follow from one-dimensional stationary phase in the
nonvanishing second derivative patch, with a smooth amplitude
supported inside it. The stationary point on a slightly larger
patch is unique and has bounded first derivative by implicit
differentiation. Where it leaves this enlargement the integral
is nonstationary. The terms beyond the indicated frequency range
again decay by integration by parts.

Use a common $\eta\asymp W^{-1/3}$ on a dyadic range of $W$.
On $|Q|>\eta$ split into dyadic sizes $\lambda$ of $|Q|$.
There are boundedly many intervals per size and per $k$.
Indeed $H_x=y^{-4}f'(x/y)$ in the chosen coordinates, so at
nonzero $k$ the ratio $x_k(y)/y$ is monotone on the patch and
at $k=0$ it is constant. The patch can be cut by rectangles,
with boundedly many boundary crossings by the bounded degrees
of the equations after clearing square roots. The second
derivative of the phase inside (7) in scaled $y$ is
$W\det(H'')/H_{xx}$, of magnitude comparable to $W\lambda$.
The ordinary second derivative bound, followed by partial
summation, costs
$O(\sqrt{W\lambda}/J+(W\lambda)^{-1/2})$ for the normalized
$y$ sum. Thus these terms together, up to logarithms, cost
$$
          \ll W/(AB)+1/A+ W^{1/6}/A+W^{-5/6}.                     \tag{8}
$$

On $|Q|\le\eta$ write $Z$ for the total angular length in (5).
For $k\ne0$ each interval of ratios of length $z_0$ maps by
$f'$ into an interval of length $O(z_0)$. The condition
$f'(x_k/y)=k L y^4/W$ then restricts $y$ to length
$O(Wz_0/(|k|L))$. Counting lattice points and summing in $k$
bounds the contribution by
$$
          \ll \log(2W)\sqrt W\, Z/A +\sqrt W/(AB).                  \tag{9}
$$
For $k=0$ on this bad set, $f'=0$ and $|f''|\gg1$ imply
$|f|\ll\eta$ by the determinant formula. After swapping axes,
the same conclusion holds in the original angular coordinate
since the gradient is small by homogeneity. Thus only the arcs
from assertion 3 can contribute, with cost at most $O(W^{-1/2})$
there. The separate treatment of zero avoids charging one
spurious stationary frequency at every direction.

## Averaging over actual integer directions

Split each $\rho_i$ into dyadic shells of size $\tau_i\le1$.
The first three shell masses, with the box normalizations from
differencing, are $O(\tau_i)$ each. For a vector shift this
follows by counting in the longer side and allowing the zero
coordinate in the shorter one. Set $U=D^8 F^{-u}$, the shorter
fourth side. On the last shell, the normalized count in any
arc of length $\ell$ is
$$
                     O(\tau_4^2\ell+\tau_4/U).
$$
To see this, cover the sector by lattice cells in the scaled
shift plane and bound the area of its thickened boundary by
perimeter times cell diameter plus a cell error. If $\tau_4<1/U$
the box count alone gives $O(\tau_4/U)$, since the zero vector
is excluded. In particular the fourth shell mass is $O(\tau_4)$.

Apply the arc bound to the superlevel sets of $Z$ as a function
of angle. The bounded number of monotone pieces proved above and
(5)–(6) give a bound for its sum divided by the **full fourth
box volume** of
$$
        O(\tau_4^2\eta+\tau_4\sqrt\eta/U).
$$
For the indicator of possible bad zero frequencies the bound
is $O(\tau_4^2\eta+\tau_4/U)$ by assertion 3. In (8)–(9)
$W\asymp W_0\prod_i\tau_i$ on this shell.
After summing, the average terminal cost is therefore bounded
up to logarithms by
$$
 \boxed{\quad
     \frac{W_0}{M}+\frac{W_0^{1/6}}{A}
       +W_0^{-5/6}+\frac{W_0^{1/3}}{AU}
       +\frac{W_0^{-1/2}}{U} .\quad}                               \tag{10}
$$
In fact each shell has at least one power of each $\tau_i$
available, and the most negative power from the estimates is
$-5/6$. Shells with $W<2$ satisfy the same summation bound by
the trivial estimate $O(W^{-5/6})$. This also accounts for
vectors on the coordinate axes.

## Checking the saving and transferring it to the growing moment

With $a=m/2-u$, $h=8d-u$, the five margins for (10) against
$D^{-16}$ are respectively
$$
  m-w-16d,\quad a-w/6-16d,\quad 5w/6-16d,\quad
      a+h-w/3-16d,\quad w/2+h-16d .
$$
All are affine in $(m,u)$. On the four vertices of (3) the
first has minimum zero and all others have strictly positive
minimum. The [exact calculation](../04-computation/experiments/torus_hardy_shifts.txt)
also checks the sides, angular polynomials and outer ranges.
This proves the required average, hence (1). At the balanced
endpoint the first term is sharp **for this estimate**.
Indeed $34d=3m-1$ and the normalized difference product is
$D^{2+4+4+8}=D^{18}$. The remaining $16$ comes from four
successive squarings. This calculation concerns the upper bound,
without claiming a disk peak attains it.

For $X=C^n$ on $\mathcal H_X$, the
[positive comparison](torus-hardy-synchronized.md#definitions-and-statements)
changes from $S$ to the rough squarefree sum in supremum norm
at cost $X^{o(1)}$ and gives a relative $O(1/u_n)$ error for
the mixed integral, where $u_n=1+\lfloor\log_2 n\rfloor$.
Thus for $r=2u_n$,
$$
        \limsup_{n\to\infty}\frac{\log(1+|I_r|)}{r\log X}
                                  \le\frac{162}{1603}.
$$
Only the volume bound $O(X\log X)$ enters in addition to (1).
The supremum bound has a fixed $\epsilon$ independent of $r$.
Using [the untrimmed estimate at $p_0=262/27$](torus-hardy-synchronized.md#an-unconditional-bound-on-the-cap)
for the first $p_0$ factors gives at each fixed $p\ge2$
$$
 E_p(S,X)\ll_{p,\epsilon} X^{1+(162/1603)(p-p_0)_++\epsilon}.
$$
At order 10 the excess is $48/1603$, still above $2(1-\rho)$.

## The displaced and original binary readings

The [sharp band transfer](../05-knowledge/results/cassidy_bias_20261231/CAP.md#the-longer-divisor-variable)
also gives (1) for $U_M(t)$ there and $M\ll t$. Indeed use the
bounded collection of smooth dyadic inputs and the frequency
multiplier with logarithmic kernel norm. On the comparable time
range their parameters are $O(F)$, using the short-radius estimate
when $M\asymp t$. Thus the exponent on $F$ in the displaced
[sign bound](../05-knowledge/results/cassidy_bias_20261231/BITS.md)
can be taken to be $\alpha$. For the original sign it can be
taken to be $324/3175$.

To check the latter, put $m_*=710/1603$, $d_*=m_*/4-\alpha$,
$M_*=F^{m_* /(1-d_*)}$ and choose the harmonic cutoff
$K\asymp F^{d_* /(1-d_*)}\max(1,M/M_*)^{3/8}$ in the
[majorant and minorant argument](../05-knowledge/results/cassidy_bias_20261231/BITS.md#cost-of-retaining-the-original-sharp-sign).
Below $M_*$ use $(KF)^\alpha$ up to subpowers for the harmonic
sum, by (1) applied at each harmonic and rapid coefficient decay.
Above $M_*$ use $(KF/\sqrt M)^{27/208}$, which decreases there.
The mean cost $M^{1/4}/K$ is also maximal at $M_*$.
All three powers at the crossing equal $F^{\alpha/(1-d_*)}$.
The same quantifiers on tables, coloring and sampling apply
as in the cited result. These are upper bounds on signed biases.

**Reproduction.** Run from the repository root.

~~~sh
python3 -B 04-computation/experiments/torus_hardy_shifts.py | diff -u 04-computation/experiments/torus_hardy_shifts.txt -
~~~
The replay verifies finite algebra and boundary tests. The
uniform analytic argument is above.
