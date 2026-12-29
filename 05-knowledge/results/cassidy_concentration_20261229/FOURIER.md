# A local limit for the high moments and a concentration it cannot detect

**PROVED.** At the critical spectral scale of the disk, the large positive
mass of [near pairs](../gauss_circle_odd_star_20261207/RESONANCE.md) has
a leading term that cancels against neighboring gap bins. This holds for
every fixed integer $q\ge73$ in moment order $2q$, including $q=80$.
The relative precision of the local theorem is the inverse radius of the
frequency annulus. The theorem covers the actual sum-of-two-squares
weights and the four-dilation filter on the
[accepted return grid](../../../research/torus-hardy-grid.md).

**PROVED limitation.** Change positive spectral weights by relative
$O(M^{-19/80})$ on that annulus. One can preserve this local limit with
its full error, preserve every exact-diagonal estimate and still plant a
spike of size $\gg M^{1/80}$ at a prescribed accepted index with
radius $\asymp M^{41/40}$. The perturbation respects the usual
normalized truncation scale. Its
second moment on the grid tends to zero. The construction is a test
of information loss in a proposed proof. It changes the coefficients,
so it gives no counterexample to Hardy.

## 1. Arithmetic pairs in a gap bin

Use $N=\sqrt M$ with $M$ large. The physical radius $t$ under study
is initially of order $M$. Put
$$
 \mu=N^{-1/2}\sum_{M<m\le2M}a_m\,\delta_{s_m},
 \qquad s_m=\sqrt m/N,\qquad
 a_m=r_2(m)m^{-3/4}.
$$
Here $r_2$ counts all signed ordered representations by two squares.
One may instead restrict to odd $m$. The continuous density on
$[1,\sqrt2]$ is $f(s)=2\pi s^{-1/2}$ in the full case, half this in
the odd case, and zero outside. Write $\check\mu(E)=\mu(-E)$ and set
$$
 \nu_q=\mu^{*q}*\check\mu^{*q},\qquad
 g_q=f^{*q}*\check f^{*q}.
$$
Thus a point of $\nu_q$ is the gap
$\Delta=\sum_{i\le q}s_{m_i}-\sum_{i\le q}s_{n_i}$ with the
product weights. Its continuum counterpart $g_q$ is Lipschitz by
convolving a bounded function of bounded variation with another
bounded function. In particular $g_q(0)=\|f^{*q}\|_2^2>0$.

**Local theorem.** Uniformly in the location of any interval $I$,
with either endpoint convention, and for fixed $q\ge73$,
$$
 \boxed{\displaystyle
 \nu_q(I)=\int_I g_q(v)\,dv+O_q(N^{-1}|I|+N^{-4}).}              \tag{1}
$$
For $T\asymp M$ put $K=TN\asymp N^3$. For fixed $u<v$, the
total **original** product weight of tuples satisfying
$$
 u\le T\left(\sum_i\sqrt{m_i}-\sum_i\sqrt{n_i}\right)\le v
$$
is therefore
$$
 N^q\left(\frac{v-u}{K}g_q(0)+O_{q,u,v}(N^{-4})\right).
$$
This evaluates the leading near-resonance term of order $N^{q-3}$.
For a signed dilation combination $r_2(m)\mapsto\sum_a c_a r_2(m/a)$
over finitely many fixed positive integers $a$, put $r_2$ equal to
zero off the integers and multiply $f$ by $\sum_a c_a/a$. Formula
(1) still holds. The multiplier for the full disk with the return
filter is $(1-1/80)(1-1/2000)$.

For any Schwartz test $W$, (1) gives
$$
 \int W(Kv)\,d\nu_q(v)
   =K^{-1}g_q(0)\int W+O_{q,W}(N^{-4}).                             \tag{2}
$$
Indeed integrate the interval errors from 0 to each argument against
$W'$ in the rescaled variable. Replacing the density by its value at
zero costs $O_W(K^{-2})$. In particular take $W=\widehat w$ for a
smooth nonnegative physical window supported in $(1,2)$, of integral
one, with $\widehat w(v)=\int w(s)e(-sv)\,ds$ and $e(u)=e^{2\pi i u}$.
Then $\int W=w(0)=0$, while $\Re W(0)=1$. So the near slice and the
rest cancel at leading order in
$$
 \frac1T\int w(t/T)\left|\sum_m a_m e(t\sqrt m)\right|^{2q}\,dt
       =N^q\int W(Kv)\,d\nu_q(v).
$$
The remaining bound from (2) is $O_q(N^{q-4})$. Its growth with $q$
is precisely the issue for pointwise control.

## 2. Fourier proof

Here are three estimates on $U=\widehat\mu$. Constants are uniform
for any subinterval of the annulus when the continuum density is
restricted in the same way.
$$
 \begin{aligned}
 U(\xi)&=\widehat f(\xi)+O((1+|\xi|)/N) && &&(3)\\
 |U(\xi)|&\ll N^{-7/320}
       &&(N^{7/8}\le |\xi|\le N^{33/8}) &&(4)\\
 |U(\xi)|&\ll N^{-19/320} &&(|\xi|\asymp N^{61/20}) &&(5).
 \end{aligned}
$$
In (3) the lattice sum is a planar Riemann sum with mesh $1/N$,
weight $s^{-3/2}$ and phase $e(-\xi s)$. The two circular boundaries
cost $O(1/N)$, and differentiation in the interior gives the other
error. Odd norms occupy two of the four parity classes. A fixed
dilation $a$ replaces the mesh by $\sqrt a/N$ with the original
factor $N^{-2}$, giving the multiplier $1/a$.

For (4) and (5), write $F=|\xi|$ and split the lattice annulus into
a fixed number of sectors. In each, use parallel lattice lines with
coordinate $x$ along the line and perpendicular distance $y$.
The phase on a line is, up to sign, $F\sqrt{x^2+y^2}/N$. Choose the
direction to ensure that its $k$th derivative has absolute value
comparable to $F/N^k$ throughout each interval.

* For $k=5$ reflect and swap the original coordinates $u,v$ so that
  $0\le v\le u$. If $v\ge u/4$, use $x=u,y=v$. Otherwise use
  $x=(u+v)/\sqrt2,y=(u-v)/\sqrt2$ along diagonals. In both cases
  $x\ge y\gg N$. The fifth derivative of the radius is
  $15y^2 x(3y^2-4x^2)/(x^2+y^2)^{9/2}$.
* For $k=4$, when $v\le u/3$ use $x=v,y=u$, and otherwise
  $x=u,y=v$. The fourth derivative is
  $-3y^2(y^2-4x^2)/(x^2+y^2)^{7/2}$.

Along each line the lattice parameter has fixed step, including
after imposing parity. Sector boundaries can be assigned to one
side. There are $O(N)$ lines, each giving boundedly many intervals
of length $O(N)$. The smooth radial weight on each has bounded
variation, so partial summation reduces to unweighted subintervals.

For completeness let $D$ be the exponential sum on such a subinterval
divided by $N$. Set $H=\lfloor NF^{-1/k}\rfloor$ and $l=k-2$.
Repeated differencing gives
$$
 |D|^{2^l}\ll H^{-1}
 +\frac1{H^l}\sum_{1\le h_1,\ldots,h_l\le H}|D_{h_1,\ldots,h_l}|.
$$
One step follows by averaging $H$ translates of the zero-extended
sequence, applying Cauchy–Schwarz over the enlarged interval and
expanding. The diagonal costs $O(1/H)$. Repeat with Jensen's
inequality on the off-diagonal averages. Each last sum is divided
by the original $N$, on the intersection of the shifted intervals.
The second derivative of its phase has size
$\asymp\lambda=F\prod_i h_i/N^k$ by integrating the original
derivative over a box. The second derivative estimate gives
$|D_{h_1,\ldots,h_l}|\ll\sqrt\lambda+1/(N\sqrt\lambda)$.
Indeed remove where the monotone first derivative lies within
$\sqrt\lambda$ of an integer, costing
$O((1+N\lambda)(1+\lambda^{-1/2}))$ sites. On each remaining
interval the successive phase increments are monotone and stay that
far from integers. Telescoping with the inverse of $e(\text{increment})-1$
costs $O(\lambda^{-1/2})$ by the cotangent formula. Trivial bounds
suffice when $\lambda$ is bounded below.

Averaging the two terms using
$H^{-1}\sum_{h\le H}h^{\pm1/2}\ll H^{\pm1/2}$ yields
$$
 |D|^{2^{k-2}}\ll F^{1/k}/N+F^{-1/k}.
$$
For $k=5$ in (4) both terms are $O(N^{-7/40})$. For $k=4$ in
(5) they are $O(N^{-19/80})$. Summing the lines with weight $N^{-2}$
proves the assertions.

Put $B=N^{33/8}$. We claim
$$
 \int_{-B}^{B}
 \left||U(\xi)|^{2q}-|\widehat f(\xi)|^{2q}\right|\,d\xi
       \ll_q N^{-1}.                                               \tag{6}
$$
On $|\xi|\le N^{7/8}$ use (3) and
$|\widehat f(\xi)|\ll (1+|\xi|)^{-1}$. The integral is bounded by
a constant depending on $q$ times
$$
 N^{-1}\int_1^{1+N^{7/8}}s\left(s^{-(2q-1)}+(s/N)^{2q-1}\right)ds
       \ll_q N^{-1}.
$$
For the rest use (4) on $2q-2$ factors. The frequencies $s_m$
are separated by $\gg N^{-2}$ and each mass is
$O_\epsilon(N^{-2+\epsilon})$ by $r_2(m)\ll_\epsilon m^\epsilon$.
Expansion of the square and the integral of an exponential give
$$
 \int_{-B}^B|U(\xi)|^2d\xi
 \ll_\epsilon (B+N^2\log N)N^{-2+\epsilon}.
$$
The row sum off the diagonal is at most a constant times
$N^2\sum_{j\le 2N^2}1/j$. Thus the exponent for the high frequency
integral is at most $17/8+\epsilon-(2q-2)7/320<-1$ for $q\ge73$
and small enough $\epsilon$. The tail of $|\widehat f|^{2q}$ is
smaller. This proves (6).

Convolve $\nu_q$ with a nonnegative smooth probability density of
support $[-N^{-4},N^{-4}]$ obtained by scaling a fixed bump.
The integral of its absolute Fourier transform beyond $B$ is
$O_A(N^4(N^{-1/8})^A)$ for any fixed $A$. Since $U$ is bounded,
Fourier inversion, (6) and the Lipschitz property of $g_q$ give
the smoothed density $g_q+O_q(N^{-1})$ uniformly. For positive
weights use the intervals enlarged and contracted at each endpoint
by $N^{-4}$ to sandwich the unsmoothed mass. For signed weights
the total variation is dominated by the corresponding convolution
with the absolute dilation coefficients. This positive envelope
already bounds each endpoint strip by $O_q(N^{-4})$. This proves
(1).

## 3. A spike invisible at this precision

Use the full or odd positive weights. On the critical band $t\asymp M$,
the difference of two truncated disk formulas already controls the
real sum at the disk phase by a subpower. To respect that constraint,
go slightly below the critical frequency cutoff by fixing
$t_0\asymp N^{41/20}=M^{41/40}$. Fix any phase $\beta\in\mathbb R$.
We construct weights $\widetilde a_m$ with
$$
 \widetilde a_m=(1+O(N^{-19/40}))a_m,\qquad
 \left|\sum_m\widetilde a_m\cos(2\pi t_0\sqrt m-\beta)\right|
             \gg N^{1/40}.                                      \tag{7}
$$
The local limit (1) holds with the same density and error, so even
at the new gap scale $K\asymp N^{61/20}$ it has relative precision
$O(N^{-19/20})$ for fixed nonempty rescaled bins around zero.
Moreover, for every subinterval $J$ of the band and every $t\ge0$,
$$
 \left|\sum_{m\in J}(\widetilde a_m-a_m)e(t\sqrt m)\right|
          \ll 1+\sqrt{t/M}.                                     \tag{8}
$$
This is compatible in the range $M\le t^2$ with the normalized
truncation-error scale from the
[grid formulas](../../../research/torus-hardy-grid.md#frequencies-and-the-discrete-off-diagonal).
The perturbation is a family of tests depending on the band and
the selected center, with no assertion of a common lattice
underlying them.

Partition $[1,\sqrt2]$ into equal intervals of length
$h\asymp N^{-1/32}$. Write $p(s)=\cos(2\pi t_0Ns-\beta)$.
On each cell let $P$ be its least-squares projection onto polynomials
through degree 63 for the measure $\mu$ there, using the local
coordinate $z=(s-\text{left endpoint})/h$.

Here $\|P\|_\infty\ll N^{-9/320}$. Indeed the Gram matrix of the
monomials $1,z,\ldots,z^{63}$ has smallest eigenvalue $\gg h$.
For the continuous measure this follows from $f\gg1$ and positivity
on the fixed finite-dimensional unit sphere of coefficient vectors.
The discrete entries differ by $O(1/N)$ by (3) at zero on subintervals
and partial summation. The vector of scalar products against $p$ has
entries $O(N^{-19/320})$ by (5) and partial summation on the same
subintervals. Multiplying by the Gram inverse gives the assertion.

Multiply each mass by $1+\sigma N^{-19/40}(p-P)(s_m)$, choosing
$\sigma\in\{-1,1\}$ to match the sign of the old integral of $p$
and either sign for zero. The masses stay positive on their support.
By (5) the old integral of $p^2$ is
$\mu(\mathbb R)/2+O(N^{-19/320})$.
The change in the integral of $p$ has magnitude $\gg N^{-19/40}$
and adds to the old absolute value, proving (7) on restoring the
factor $N^{1/2}$.

For $t\ge t_0/2$, absolute summation costs $O(N^{1/40})$
as required by (8). For smaller $t$, the projection term costs
$O(N^{1/40-9/320})=O(1)$ and the two shifted frequencies
$N(t\pm t_0)$ both satisfy (5). They cost
$O(N^{1/40-19/320})=O(1)$, uniformly in $J$.

To verify (1) it suffices to retain (6). In the low range
$|\xi|\le N^{1/64}$, Taylor expansion cell by cell through degree
63 bounds the Fourier change by
$$
 O\left(N^{-19/40}(|\xi|h)^{64}\right)=O(N^{-1-19/40}).
$$
After integration over that range its effect is $O_q(N^{-1})$.
For $N^{1/64}\le|\xi|\le N^{7/8}$, (3) and the total variation
of the change give $O(N^{-1/64})$ for the new transform. Its
$2q$th power integrates to $O_q(N^{7/8-2q/64})=O_q(N^{-1})$.
Beyond this range the change $O(N^{-19/40})$ preserves (4), and
the same spacing proof applies. This completes the local limit
for the perturbed family. For each fixed $q$ every nonnegative
exact-diagonal product weight also changes by relative
$O_q(N^{-19/40})$.

## 4. At an accepted angular return

Use $x_j=(\delta j)^{4/3}$ and $t_j=\sqrt{x_j}$ as in the
[grid theorem](../../../research/torus-hardy-grid.md). On a block
where $t_j\asymp N^{41/20}$ there are $\asymp N^{123/40}$ indices
and successive $t_j$ have spacing $\asymp N^{-41/40}$. Any fixed
positive-density angular selection from that theorem retains
$\asymp N^{123/40}$ of them. Choose $t_0$ at any one of these
retained indices, and put $\beta=3\pi/4$. Then the selected average
of the $2q$th power of the absolute real sum in (7) is at least
$$
                           c_q N^{q/20-123/40}.
$$
For $q=80$ the exponent is $37/40$. On the same block the second
moment tends to zero for both families.

To see this last fact write $S(t)=\sum \widetilde a_m e(t\sqrt m)$.
The frequencies have spacing $\gg1/N$ and
$\sum|\widetilde a_m|^2\ll_\epsilon N^{-1+\epsilon}$.
The previous row-sum proof, on any interval $J$ of length
$\asymp N^{41/20}$, gives
$$
 \int_J (|S|^2+N^{-2}|S'|^2)\ll_\epsilon N^{41/20-1+\epsilon}.
$$
On disjoint intervals of length $cN^{-41/40}$ around the samples,
the fundamental theorem of calculus and Cauchy–Schwarz bound each
sample square by $O(N^{41/40})$ times the corresponding local integral.
Use a slightly enlarged $J$ and divide by the number of accepted
samples. The result is $O_\epsilon(N^{-1+\epsilon})$.
The same argument applies to the difference of the two spectra.
Thus replacing this band in a normalized approximation changes
neither a limiting distribution nor a bounded limiting second
moment. The large powers can nevertheless change drastically.

The construction allows deliberate dependence on the physical
radius in the spectral weights. The true $r_2(m)$ is fixed by
arithmetic. A successful extension from the local theorem to the
[unbounded powers](../cassidy_tournament_20261229/ENERGY.md) must
exploit information that excludes such a coherent modulation.
