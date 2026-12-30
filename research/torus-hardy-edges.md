# A strict gain at both ends of the signed fourteen-count test

**PROVED with the cited exponential sum theorem.** Let
$\beta=2(1-\rho)$, using the [certified interval](../05-knowledge/results/cassidy_tournament_20261229/angle.out).
At order $160$ the bound $O(R^\beta)$ holds for the contribution
of any subcollection of the following dyadic bands $1\le M\le R$
in the [autocorrelation statistic (2)](torus-hardy-autocorrelation.md).
$$
 \boxed{\quad
 M\le R^{2\beta/67+3\cdot10^{-12}}
 \quad\text{or}\quad
 M\ge R^{1-\beta/77-10^{-13}} .\quad}                              \tag{1}
$$
The [refined site argument](torus-hardy-sites.md) further extends
the second range to $M\ge R^{1-\beta/76.88}$. The gains beyond
the previous limiting exponents are small. The
proof gives a strict saving before the subpower losses, including
at the two displayed endpoints. The middle estimate is **OPEN**.

For example at $R=M^{41/40}$ the same argument gives the
single-band signed bound
$$
           O_\epsilon(M^{1107529/575400+\epsilon})
              = O_\epsilon(M^{1.9247984011\ldots+\epsilon})
$$
in place of the [sixth-moment exponent](../05-knowledge/results/cassidy_near_zero_20261229/EXPANSION.md)
$77/40$. The required exponent there is $41\beta/40=0.0062747\ldots$.
This is a bound on the combination, with the $\sqrt M$ weight.
The [concurrent cubic saving](../05-knowledge/results/cassidy_six_20261229/ERROR.md)
obtains the same $k=22$ exponent on the smoothed tents, optimizes
the long-band family and treats the high endpoint. Below we give
the transfer to the original smooth autocorrelation and use the
derivative estimate directly on the other end as well.

## Two uses of the same exponent pair

Use the actual smooth disk sum
$S_M(t)=\sum_m\phi(m/M)r_2(m)m^{-3/4}e(t\sqrt m)$ in the
[band notation](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md).
Write
$$
 B(X,M)=\frac{\sqrt M}X\int_X^{2X}|S_M(t)|^{160}\,dt,\qquad
 u=\frac2{(k-1)^2(k+2)},\quad c=\frac{3k-2}{k(k-1)(k+2)},
 \quad b=\tfrac12-c.
$$
Here $k$ is any fixed integer at least 8. The input is
[Heath-Brown, Theorem 3 and (5)–(6), p. 4](https://arxiv.org/pdf/1601.04493#page=4),
also used for $k=8,9$ in the [reciprocal phase argument](../05-knowledge/results/cassidy_concentration_20261229/TURN.md).
For length $N$, phase size $F\ge N$ and all derivative orders
$j\ge3$ of size $\asymp_j F N^{-j}$ on a subinterval of $(N,2N]$,
the bound is $O_\epsilon((F/N)^u N^{1-c+\epsilon})$. The constants
may depend on $k$ and the derivative comparisons. Both applications
below have exactly the required derivatives. No uniformity in $k$
or numerical bound on the implicit constant is used.

### Short spectral bands

For $X\ge M$ one has
$$
       \sup_{t\asymp X}|S_M(t)|
            \ll_\epsilon X^{u+\epsilon} M^{1/4-c/2}.                \tag{2}
$$
Indeed use $r_2(m)=4\sum_{dn=m}\chi_{-4}(d)$ and split at $d=n$.
Fix the smaller factor $a\le\sqrt{2M}$, so the longer variable
has size $N\asymp M/a\gg\sqrt M$. When the character acts on
the longer variable split it into classes modulo four. On each
progression the phase is $t\sqrt{a(lx+r)}$, with $l=1$ or 4 and
$F\asymp X\sqrt M$. A bounded number of dyadic intervals suffices,
and partial summation costs $O(M^{-3/4})$. The saving relative
to the length bound is at least the one given by
$(F/N)^u N^{-c}\ll X^u M^{-c/2}$. Sum the lengths over $a$.
This step uses the divisor formula even when the prime test will
later discard some tuples.

For $M\le X^{1/4096}$ insert (2) for 146 factors after the
[absolute order-14 estimate (6)](../05-knowledge/results/cassidy_same_shells_20261229/BANDS.md#more-of-the-160th-moment-is-controlled).
It follows that
$$
                 B(X,M)\ll_\epsilon
               X^{146u+\epsilon} M^{67/2-73c}.                       \tag{3}
$$
With $k=10945$ the first exponent in (1) is strictly below
both $1/4096$ and $(\beta-146u)/(67/2-73c)$.

### Long spectral bands

Put $X\ge M$. On this range
$$
 B(X,M)\ll_\epsilon X^\epsilon
 \left[1+\frac{\sqrt M}{X}(X/M)^{79}
                 + M^{u/b}(X/M)^{79-1/b}\right].                    \tag{4}
$$
This is also the [concurrent estimate (2)](../05-knowledge/results/cassidy_six_20261229/ERROR.md#a-family-of-estimates).
To spell out the parameters, the
[completed-square calculation](../05-knowledge/results/cassidy_concentration_20261229/TURN.md#a-reciprocal-phase-in-the-gram-estimate)
at time difference $z$ with $D=|z|/\sqrt M\gg1$ leaves a
sum of length $\asymp D$, phase $M D^2/(4l)$ and bounded variation
amplitude, with prefactor $O(D^{-1/2})$ in the normalized Gram
kernel. Here $F\asymp M D$. The derivative comparisons give
$O_\epsilon(M^u D^{b+\epsilon})$ for that kernel. By
[the large-value proof](../05-knowledge/results/cassidy_six_20261229/ERROR.md#counting-the-high-values-before-integrating),
after counting $1/\sqrt M$-separated readings above $V\ge1$,
a dyadic height costs
$$
   \ll_\epsilon X^\epsilon
       \left(\frac{\sqrt M}X V^{158}
              +M^{u/b} V^{158-2/b}\right).
$$
Both height powers are positive. Use the
[physical upper bound (3)](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs)
$V\ll_\epsilon X^\epsilon(X/M)^{1/2}$ and the second moment
below 1 to obtain (4).

With $y=1-\log M/\log X$ the exponents after the 1 in (4) are
$$
            -1/2+(157/2)y,\qquad
            77y-\frac{(2c+u)y-u}{b}.
$$
For $k=6290$ both are strictly below $\beta$ for
$0\le y\le\beta/77+10^{-13}$. At $X=M^{41/40}$ take $k=22$,
which gives the exponent stated above after converting to base $M$.

## Passing to the actual gap counts

Use the absolute value of the **combined physical kernel** $K$
of the autocorrelation proof. It is $O(v^{26})$ at zero and
Schwartz at infinity. The [original prime deletion](torus-hardy-autocorrelation.md#the-measure-and-the-bump)
allows the restricted polynomial in place of $|S_M|^{160}$ with
at most a constant multiple of this positive bound plus
$O_\epsilon(M^{-1/2+\epsilon})$ before the $\sqrt M$ weight.
The omission of tiny gaps costs $O(R^{-3/2})$ in total.
For $|t|<M$ use the short-radius and origin calculations in
[that proof](torus-hardy-autocorrelation.md#comparing-the-geometric-difference-to-the-finite-statistic),
at total cost $O_\epsilon(R^\epsilon)$.

For $|t|\asymp X\ge M$ pay
$O_A((X/R)\min((X/R)^{26},(X/R)^{-A}))$ times $B(X,M)$
for each positive or negative interval. The powers of $X$
in (4) at fixed $M$ are bounded and nonnegative after writing
the middle term as $M^{-1/2}(X/M)^{78}$. Thus the sum is
bounded by the same right side at $X=R$. The same argument
works for (3) where applicable. For low $M$ in (1), (3)
applies down to $X=R^{9/10}$ as $4096(2\beta/67+3\cdot10^{-12})<9/10$.
Below this use the trivial bound $O(M^{40+1/2})$ and the
vanishing of the kernel. The same reasoning applies to a common
smooth average of the fourteen tents, whose transform is Schwartz.
Choosing the losses smaller than the strict endpoint margins
pays for summing dyadic bands. This proves (1).

## Both limiting powers at every fixed higher order

Let $p=2q\ge160$ be fixed. Put $x_0=2\beta/(q-13)$ and
$y_0=\beta/(q-3)$. There exist $x_p>x_0$ and $y_p>y_0$ such
that the same endpoint conclusion holds for
$M\le R^{x_p}$ or $M\ge R^{1-y_p}$ at order $p$ with the
[corresponding number of counts](torus-hardy-autocorrelation.md#all-higher-orders-and-the-remaining-question).
Indeed for $x=\log M/\log X$ in the small range and $y=1-x$
in the large range the two budgets before epsilon are respectively
$$
 (q-13)x/2+(p-14)(u-cx/2),\qquad
 \max\{0,-1/2+(q-3/2)y,(q-3)y-((2c+u)y-u)/b\}.
$$
The first expression follows from (2) on $p-14$ factors.
The second uses the preceding height calculation with 158
replaced by $p-2$. Choose fixed $k$ sufficiently large that
$u/c=2k/((k-1)(3k-2))<\min(x_0/2,2y_0)$ and both nonconstant
endpoint envelopes are increasing. This puts the first expression
strictly below $\beta$ at $x_0$ and the second strictly below
$\beta$ at $y_0$. Continuity gives the two enlargements.
Keep $4096 x_p<9/10$ and $(p/4+1/2)x_p<0.01$, possible since
these are strict at $x_0$. The transfer through the physical
kernel is unchanged with zero order $2\lceil(p/4-1)/3\rceil$
and a sufficiently large Schwartz decay order. This is
order-by-order control of the ends. Their movement toward 0
and 1 leaves any fixed interior power untreated as $p$ grows.

The [exact arithmetic replay](../04-computation/experiments/torus_hardy_coprime.txt)
checks the inequalities with rational endpoints, including that
the old limiting exponents with the new increments would fail
the old budgets. The analytic estimates are written arguments.
No asymptotic claim is inferred from numerical sampling.
