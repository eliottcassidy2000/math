# Counting the resonant frequencies after four differences

**PROVED with the cited inputs.** Put $F=t\sqrt M$ for $t\ge1$,
$1/2\le M\ll t$. For the smooth disk band with fixed smooth cutoff
$\phi$ supported on $[1/2,2]$,
$$
 S_M(t)=\sum_{j\ge1}r_2(j)j^{-3/4}\phi(j/M)e(t\sqrt j),
 \qquad e(x)=\exp(2\pi i x),
$$
the estimate is
$$
 |S_M(t)|\ll_\epsilon (2+F)^{\alpha+\epsilon},
 \qquad \boxed{\alpha=297/2945=0.1008488964\ldots}.                \tag{1}
$$
It also holds for the [sharp band](../05-knowledge/results/cassidy_bias_20261231/CAP.md#the-longer-divisor-variable).
This improves the [anisotropic second shift](../05-knowledge/results/cassidy_bias_20261231/TURN.md)
with exponent $1188/11765$ in the joint parameter $F$.
Hardy's conjecture and the zero limsup remain **OPEN**. There is
no improvement asserted in the radius alone.

We change both of the first two shift boxes. If either turns too
far, we spend its small probability on later **axial** differences,
so the final model still has two directions close to the longer
axis. Off balance we also use an arithmetic restriction. A short-axis
stationary frequency $k$ on an almost singular Hessian patch can
contribute significantly only when a particular multiple of $k$
is near an integer. The two cases where a gradient component
nearly vanishes require separate angular estimates.

## Outer ranges and schedules

Use the [dyadic divisor split](torus-hardy-divisor-shifts.md#locating-the-narrow-range)
of $r_2(j)=4\sum_{ab=j}\chi_{-4}(a)$. For large $F$ write
$$
 M=F^m,\quad A\asymp F^a,\quad B\asymp F^b,\quad
 a=m/2-u,\quad b=m/2+u,\quad u\ge0,
 \qquad D=F^d,\quad d=m/4-\alpha .
$$
Here $A,B$ are the two divisor lengths in increasing order.
After dividing by $AB$ and extracting $M^{-3/4}$ we seek
$O_\epsilon(F^\epsilon D^{-1})$ on each smooth piece. Work on
fixed progressions modulo four with the character constant.
For $m\le4\alpha$ or bounded $D$ use the absolute estimate.
For $m\ge m_*=1314/2945$ use the
[disk convolution bound](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs)
from [Huxley's estimate](https://doi.org/10.1112/S0024611503014485),
since $(27/208)(1-m_*/2)=\alpha$.
For $u\ge116d/63$ the fifth derivative in the longer variable
has magnitude comparable to $FB^{-5}$ and constant sign.
[Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493#page=3)
and partial summation give the normalized cost up to $F^\epsilon$
$$
 (FB^{-5})^{1/20}+B^{-1/20}+F^{-1/50}.
$$
The respective conditions $5b-1\ge20d$, $b\ge20d$, $1/50\ge d$
hold by the endpoint checks below.

For the remaining range we use the same
[four differencings](torus-hardy-divisor-shifts.md#the-four-steps).
Use scaled coordinates $x,y$ obtained by dividing the short and
long variable by $A,B$ respectively. At step $i$ use volume
$F^{2^i g}$ with $g=d$ initially. Write $l=2^{i-1}g$.

* L varies only the longer variable by up to $F^{2l}$.
* V uses the two sides $F^{l-u},F^{l+u}$.
* A mixed box at step $i=1,2$ uses sides
  $F^{l-\kappa_i d-u},F^{l+\kappa_i d+u}$ with
  $\kappa_1=1/5$, $\kappa_2=1/4$. For its scaled
  vector $(s,t')$, write $+$ if $|s|\le\delta |t'|$ and $-$
  otherwise, with a sufficiently small fixed $\delta>0$.
  After a minus at step $i$, change $g$ for **all subsequent**
  boxes to $d-2\kappa_i d/2^i$.

Round sides to comparable lengths in the progressions.
The following table lists all branches, with the two endpoints
of a range allowed either adjacent rule. The last column specifies
$W_0=F^w$, the upper phase scale after centering.

| $u/d$ | Steps | Final $g/d$ | $w-(1-2m)$ |
|---|---|---:|---:|
| $[0,3/5]$ | $-LLV$ | $4/5$ | $84d/5-2u$ |
| $[0,3/5]$ | $+-LV$ | $7/8$ | $339d/20-u$ |
| $[0,3/5]$ | $++VV$ | $1$ | $309d/20$ |
| $[3/5,6/5]$ | $L-LV$ | $7/8$ | $71d/4-2u$ |
| $[3/5,6/5]$ | $L+VV$ | $1$ | $65d/4-u$ |
| $[6/5,116/63]$ | $LLVV$ | $1$ | $18d-2u$ |

Here is the mass bookkeeping. On a minus branch both scaled
components are $O_\delta(F^{l-\kappa_i d}/\sqrt M)$, so the branch
has mass $O_\delta(D^{-2\kappa_i})$ with the **full** mixed denominator.
Factor this out, using the smaller enclosing box for subsequent
averages. Its normalized mass is bounded, including for axis
vectors. For each of the first three nonzero shifts the dyadic
shell of relative length $\tau$ has mass $O_\delta(\tau)$
in these normalizations. Count the longer coordinate out to
relative length $O(\tau)$, allowing the whole shorter side.
If a nonzero vector occurs the longer count before rounding
is bounded below by a positive constant, even if that coordinate
is zero. This works also for the plus box with upper scaled length
$O(F^{l+\kappa_i d}/\sqrt M)$. For L the scale is $F^{2l}/B$ and
for V it is $O(F^l/\sqrt M)$. Multiplying the four scales by
$F$ gives the table.

At each step the normalized squared sum costs the reciprocal
volume plus the average absolute next correlation. This holds
inside the preceding averages by Cauchy with bounded total mass.
A terminal bound $O_\epsilon(F^{\epsilon-16g})$ therefore gives
$O_\epsilon(F^{\epsilon-2^i g})$ after taking the $4-i$ later
square roots. At the minus step the factored mass restores exactly
the required exponent, $2^ig+2\kappa_i d=2^id$. The earlier roots and
the zero differences thus have their original budgets. No
normalization by a possibly tiny number of surviving shifts occurs.

## What must improve in the terminal sum

The largest scaled step is $O(F^{8g}/\sqrt M)$. Centering all
differences as in [the centered model (4)](torus-hardy-divisor-shifts.md#the-four-steps)
gives an error $O(W_0 F^{16g}/M)$, also with any fixed number
of scaled derivatives. This is bounded by the first margin below
and goes into the amplitude. On relative shells $\tau_i$ the phase
is $W H(x,y)$ up to that smooth error, where
$W\asymp W_0\prod_i\tau_i$. Two directions among the first three
are within $O(\delta)$ of the $y$ axis up to sign. Commute the
derivatives so the remaining arbitrary direction is called 3.
At zero perturbation, with unit directions $(a_i,b_i)$, we have
up to a constant absorbed in $W$,
$$
 H=y^{-3} f(v),\quad v=x/y,\quad
 f(v)=v^{-3/2}\{a_3a_4+3(a_3b_4+b_3a_4)v-15b_3b_4v^2\}.
$$
In all branches $f$ is linear in direction 4. It is a bounded
degree polynomial times a fixed half-integer power of $v$, uniformly
close to this model in each fixed smooth norm on the compact positive
ratio interval. The [stability argument](../05-knowledge/results/cassidy_bias_20261231/TURN.md#stability-for-the-remaining-directions)
applies with two small perturbations since it only uses this
closeness, including derivatives in the fourth angle, and bounded
algebraic complexity. In particular for $Q=v^5(12ff''-16(f')^2)$
the length at $|Q|\le\eta$ is $O(\sqrt\eta)$, its angular mean
is $O(\eta)$ and its angular variation is $O(\sqrt\eta)$.
The possible bad zero frequencies still have arcs of length
$O(\eta)$ in total.

With $U=F^{8g-u}$ the shorter fourth side, the
[ordinary terminal estimate (10)](torus-hardy-divisor-shifts.md#averaging-over-actual-integer-directions)
is, suppressing powers of $\log F$,
$$
   W_0/M+ W_0^{1/6}/A + W_0^{-5/6}
                  +W_0^{1/3}/(AU)+W_0^{-1/2}/U .                    \tag{2}
$$
Its five margins against $F^{-16g}$ are
$$
 m-w-16g,\quad a-w/6-16g,\quad 5w/6-16g,\quad
 a+8g-u-w/3-16g,\quad w/2+8g-u-16g .                                \tag{3}
$$
They suffice except that we refine the last two rows of the
table when $m\ge11/25$. In these two rows put
$$
      e_0=99u/58,\qquad \nu=F^{-e_0},\qquad \mu=\nu^2 .
$$
We will multiply the second term of (2) by $\nu^{1/3}$,
and the fourth by $\nu^{-1/3}$, with additional costs specified
below. Here $g=d$.

## Two small-gradient estimates

Work in a patch with $|H_{xx}|\gg1$, so $|f''|\gg1$. Write
$$
 G=-3f-vf',\qquad H_x=y^{-4}f',\qquad H_y=y^{-4}G,
 \qquad Q=4v^5(f'G'-G f'').
$$
On a common dyadic scale $W\gtrsim B$ use
$\eta\asymp W^{-1/3}\nu^{-2/3}$. This is $O(\nu)$ since
$b\ge5e_0$. Use a common threshold within a shell when
averaging angles. For $\nu\le h\le O(1)$, either restriction
$$
   |Q|\le\eta,\quad |f'|\le C h
   \qquad\text{or}\qquad
   |Q|\le\eta,\quad |G|\le C h                                      \tag{4}
$$
has mean length in $v$ over the fourth angle $O(\eta h)$.

Indeed in the first case $|f|\ll\eta+h^2\ll h$ by the
formula for $Q$. In the second $|f'G'|\ll h$. Since
$G'=-4f'-vf''$, at least one factor has magnitude bounded
below. Thus either the first case applies or $|G'|\ll h$.
Consequently the determinant of the two coefficient rows in
direction 4, for $(f,f')$ or $(G,G')$, is $O(h)$. At zero
perturbation these determinants are respectively
$$
 \frac{3}{v^3}(a_3^2-10a_3 b_3 v-15b_3^2v^2),\qquad
 \frac{45}{4v^3}(a_3^2-14a_3 b_3 v-35b_3^2v^2).
$$
With $s=a_3/(b_3v)$ their quadratics have simple roots and
resultants $230400,5017600$ with the polynomial
$(s+1)(s^3-25s^2+175s+105)$ from the
[angular discriminant (6)](torus-hardy-divisor-shifts.md#angular-sublevels).
The axis cases have no determinant zeros. By compactness and
simplicity in $v$, this restricts $v$ to intervals of total
length $O(h)$ **independent of direction 4**, where the angular
discriminant of $Q$ stays away from zero, for sufficiently small
$h,\delta$. There the angular measure is $O(\eta)$ per $v$.
For larger $h$ the ordinary angular mean suffices.

For the discrete fourth-direction sum, the sector estimate in
the proof of (2) therefore gives, with the full denominator,
$$
       O(\tau_4^2\eta h+\tau_4\sqrt\eta/U).                          \tag{5}
$$
One can simply intersect the old sublevel with the fixed
determinant intervals just obtained. This preserves the
bounded-degree variation argument as their endpoints are
independent of the last angle. For large $h$ use the entire
old sublevel. This argument gains $h$ in the mean only.

## Counting near integers in the second frequency

Use the [stationary phase formula (7)](torus-hardy-divisor-shifts.md#counting-stationary-frequencies).
If both pure curvatures are small, the nondegenerate estimate
there suffices. If using the longer axis for stationary phase,
the second term in (2) uses $B$ in place of $A$ by keeping the
actual stationary length throughout (8) and (9) there. The
other terms may retain the larger bounds in (2). For the
short-axis patches with $W\lesssim B$ the old second term
summed over these shells costs at most
$B^{1/6}B/(AW_0)$ up to logarithms. Indeed each shell mass is
$O(\prod_i\tau_i)$ and $W_0\gtrsim B$. The other terms use (2).
This also covers the trivial treatment at $W<2$.

Consider the remaining short-axis patches with $W\gtrsim B$.
Let $L=A/4$, $J=B/4$ up to the fixed length normalizations.
The integer $k$ after Poisson summation satisfies $|k|\ll W/L$,
and stationary phase gives the factor $W^{-1/2}$ times a
normalized sum over $y$ of mesh $1/J$, with $H_x=kL/W$.
For $k=0$ use the original threshold $W^{-1/3}$ throughout.
This one frequency costs, after averaging, at most the third
and fifth terms of (2), plus the usual curvature and error
terms $O(W_0/M+1/A)$. For $k\ne0$ on $|Q|>\eta$, the ordinary
second derivative test in $y$ now costs
$O(W/M+\eta^{-1/2}/A)$ up to logarithms since there are
$O(W/L)$ such indices. This gives the desired factor $\nu^{1/3}$.

On $|Q|\le\eta$, any interval in $v$ of length $z_0$ restricts
$y$ to length $O(Wz_0/(|k|L))$ by $f'=kLy^4/W$. Hence on a
set of length $Z$ made of boundedly many such intervals the
cost for nonzero indices in a list $\mathcal K$ is at most
$$
    O\left(\frac{\sqrt W}{A}Z\sum_{k\in\mathcal K}|k|^{-1}
              +\frac{\sqrt W}{M}\right).                           \tag{6}
$$
For either small component $|f'|\le\nu$ or $|G|\le\nu$ use
all indices and (5) with $h=\nu$. The mean part of (6) thus
costs $\sqrt W\,\eta\nu/A=W^{1/6}\nu^{1/3}/A$ and its discrete
error costs $W^{1/3}\nu^{-1/3}/(AU)$, omitting shell masses
and logarithms.

On the remaining set split $|f'|\asymp h\gtrsim\nu$ dyadically.
Split the ratio intervals also at zeros of $Q$ and at the
gradient thresholds, independently of $k$. There are boundedly
many pieces per size. On a piece the phase derivative in units
of one $y$ step is
$$
  (W/J)H_y=k\,s(v),\qquad s(v)=\frac{L}{J}\frac{G(v)}{f'(v)},
  \qquad s'(v)=\frac{L}{J}\frac{Q(v)}{4v^5 f'(v)^2}.
$$
It is monotone along a stationary branch since $v$ is monotone
and $Q$ has constant sign there. It has magnitude $\gg\nu$
as $|G|>\nu$ and $W\gtrsim B$. Indices whose derivative
never comes within $\mu$ of an integer on the stationary
piece therefore cost in aggregate $O(\sqrt W/(M\mu))$ by
the first derivative test and partial summation. In this range
$u$ is bounded below by a positive constant, so $\nu\to0$.

For the other indices the nearby integer is nonzero. Fix
$s_0=s(v_0)$ anywhere on the common ratio interval. Its length
is $O(\sqrt\eta)$, so an integer $j\ne0$ must satisfy
$$
    |ks_0-j|\le R,\qquad R=\mu+C\frac{\sqrt W}{B\nu h^2},
    \qquad |s_0|\ll F^{-2u}/h .                                    \tag{7}
$$
This follows from $|k|\ll W/A$ and
$\eta^{3/2}\asymp W^{-1/2}\nu^{-1}$. For $R<1/2$ there are
$O(1+R/|s_0|)$ indices per $j$ with
$|k|\asymp |j|/|s_0|$. Thus the harmonic sum in (6) is
$O((R+|s_0|)\log F)$, also using the trivial bound for larger
$R$. The mean term in (5) has the factor $h$, and
$$
     h(R+|s_0|)\ll \nu^2+\frac{\sqrt{W_0}}{B\nu^2}+F^{-2u}
                              \ll \nu
$$
since $b-w/2\ge3e_0$ and $e_0\le2u$. For the discrepancy in
(5) use just the trivial harmonic sum. This proves the two
claimed replacements in (2). All bounds are uniform over
the first three shifts. Each small shell retains at least
one mass power of each relative length, sufficient for all
negative exponents of $W$ as in the ordinary argument.

## Exact checks and consequences

On refined rows add $e_0/3$ to margin 2 and subtract $e_0/3$
from margin 4 in (3). The six additional margins are
$$
 b-w/6-16d,\quad a-b/6-16d+w-b,\quad w-b,\quad
 b-w/2-3e_0,\quad m-w/2-2e_0-16d,\quad b-5e_0.
$$
They account respectively for the longer stationary axis,
small shells, the shell split, (7), the nonresonant sum and
the threshold in (4). The residual $1/A$ fits by the improved
second margin since $w\ge b\ge5e_0$. All margins are affine
on each indicated region. The [exact vertex checks](../04-computation/experiments/torus_hardy_alignment.txt)
give nonnegative minima. The margins of the fifth derivative,
the refined second term and the fourth-direction discrepancy
vanish together at $m=m_*$, $u=116d_*/63$ on the LLVV row.
In fact the choice of parameters comes from solving
$$
  5b-1=20d,\qquad a-w/6+e_0/3=16d,\qquad
  a+8d-u-w/3-e_0/3=16d,\qquad
  m/4-d=(27/208)(1-m/2).
$$
The solution has $u=58/2945$, $e_0=99/2945$ and $d_*=63/5890$.
These inequalities prove (1), absorbing logarithms in $F^\epsilon$.
As controls, using ordinary LLVV everywhere would give first
margin $-74/2945$ at balance and second margin $-33/2945$
at the outer threshold, both at $m=m_*$. The new argument
requires both changes. No optimality of the schedule is asserted.

Apply the [sharp transfer and growing-order comparison](torus-hardy-divisor-shifts.md#checking-the-saving-and-transferring-it-to-the-growing-moment).
For $X=C^n$, $r=2(1+\lfloor\log_2 n\rfloor)$ and $p_0=262/27$,
$$
 \limsup_n\frac{\log(1+|I_r|)}{r\log X}\le\alpha,\qquad
 E_p(S,X)\ll_{p,\epsilon} X^{1+\alpha(p-p_0)_++\epsilon}
 \quad(p\ge2\text{ fixed}).
$$
At order ten the excess is $88/2945$, still greater than
$2(1-\rho)$. The [original sharp sign argument](../05-knowledge/results/cassidy_bias_20261231/TURN.md#the-new-bottleneck-and-the-signed-consequences)
uses $d_*=63/5890$ and hence $\alpha/(1-d_*)=594/5827$.
For the displaced sign the exponent is $\alpha$. The sign
estimates retain their original quantifiers and normalizations.

## Conditional change of the radius input

**CONDITIONAL** on the squared-radius estimate
$O_\epsilon(x^{209/670+\epsilon})$ of
[Cen, Gao, Zhang and Zhang](https://arxiv.org/abs/2610.21730).
We use it as a hypothesis without certifying the preprint.
In the [concurrent radius calculation](../05-knowledge/results/cassidy_overlap_20270101/UNIT.md#conditional-improvement-at-a-single-point)
this gives exponent $1909/19548$. With the six branches above,
the joint bound and the limsup instead have exponent
$$
                \alpha'=3569/36588=0.09754564\ldots .
$$
Indeed replace $\alpha,m_*,d_*$ by
$3569/36588,3889/9147,80/9147$. The upper crossover is
$\alpha'=(83/670)(1-m_*/2)$. From $4\alpha'$ to $41/100$
use the sixth derivative on the longer axis as in the cited
calculation. Its margins at balance are
$3m-1-30d,m/2-30d,1/90-d$ and only improve or persist off
balance. From $41/100$ to $m_*$ choose the three breakpoints
in $u/d$ as $3/4,5/4,3$. Use the fifth derivative beyond
the last and the same six branches with **ordinary** (3)
everywhere below it. The vertex check includes these
parameters. The [conditional moment input](../05-knowledge/results/cassidy_overlap_20270101/UNIT.md#the-tenth-order-implication)
also allows $p_0'=836/83$ instead of $262/27$.
This last change uses an additional large-value argument
and does not follow just from improving the cap maximum.

**FINITE-EXACT reproduction** from the repository root with SymPy.

~~~sh
python3 -B 04-computation/experiments/torus_hardy_alignment.py | diff -u 04-computation/experiments/torus_hardy_alignment.txt -
~~~

The script checks polynomial identities, box sizes and affine
inequalities. The uniform analytic estimates are proved above.
