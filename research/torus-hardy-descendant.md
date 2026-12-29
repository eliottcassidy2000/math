# Recovering a peak from bounded readings near one distant descendant

**PROVED with the same truncated circle input as [coefficient recovery](torus-hardy-recovery.md).**
At every root, including each exceptional root, one can recover the entire
driving band of the signed error from individually small readings around
one specified descendant. The local average need not be centered at a
typical index. The absolute norm of the resulting linear operator grows
as a square root. The required cancellation for the true inputs remains
**OPEN**.

## A window centered at a chosen descendant

Use $t_i=(\delta i)^{2/3}$, $Y_i=t_i^{-1/2}LP(t_i^2)$,
$c_m(t)=\cos(2\pi t\sqrt m-3\pi/4)$ and the signed coefficient $b(m)$
of [the individual moment proof](torus-hardy-moments.md).
Fix $0<\nu<1/4$. Take any $j$ with $R\le t_j\le2R$, and set
$$
 s=\left\lceil(\log R)^6/\log400\right\rceil,\quad
 T=400^s R,\quad i_*=8000^s j,\quad H=\lceil T^{3/4+\nu}\rceil.
$$
Thus $t_{i_*}=400^s t_j$ exactly by $80\cdot2000=20^4$.
Use the interval $|i-i_*|\le H$. Select the shared returns in it or
require a growing number of consecutive depths at each selected $i$
by the following uniform rule. Take $W=\lceil e^{\sqrt{\log R}}\rceil$.
Choose the largest $l\le\sqrt{\log R}$ for which every interval of
$W$ consecutive positive indices anywhere meets the roots satisfying
both gates at depths $0,\ldots,l-1$. The [compactness proof](torus-hardy-exceptions.md#an-adaptive-choice-of-depth-that-preserves-every-power-sized-peak)
gives $l\to\infty$. One may instead require this window property
only within the chosen interval. In either case the selected set $D$
has size at least $\lfloor(2H+1)/W\rfloor$.

Set $U=\exp(3\log R/\log\log R)=R^{o(1)}$ and write
$\mathcal T_U(y)=y\mathbf1_{|y|\le U}$. Then uniformly in the root and in
every integer $1\le m\le R^2$,
$$
    2\pi\mathbb E_D[\mathcal T_U(Y_i)c_m(t_i)]
       = b(m)m^{-3/4}+O(R^{-5}).                                    \tag{1}
$$
The denominator counts all eligible indices, even those with erased
readings. Multiplication by $m^{3/4}$ and rounding gives the exact integer
$b(m)$, and hence all $r_2(m)$ through $R^2$ by the
[two-factor inversion](torus-hardy-recovery.md#one-coefficient-at-a-time).
Only the values $|Y_i|\le U$ and the positions of these values are needed.
The selected indices are near an exact descendant. They need not be
exceptional and the descendant itself need not pass the gates.

For any $1\le a\le2$ put $N=\lfloor R^a\rfloor$ and
$$
    K_j(i)=2\sum_{1\le m\le N}c_m(t_j)c_m(t_i).
$$
Substitution into the [truncated circle formula](torus-hardy-recovery.md#one-coefficient-at-a-time)
at the root gives
$$
  \boxed{Y_j=\mathbb E_D[\mathcal T_U(Y_i)K_j(i)]
      +O(R^{(1-a)/2+o(1)}).}                                        \tag{2}
$$
The summed coefficient error is $O(R^{-3})$. At $a=1$ the
remainder in (2) is subpower, and at $a=2$ it is
$O(R^{-1/2+o(1)})$. This is a long-range identity. The depth grows
faster than $\log R$ to achieve the subpower threshold $U$.

## Proof of recovery

Write $M=\lfloor R^{24}\rfloor$ and
$S_M(t)=\pi^{-1}\sum_{m\le M} b(m)m^{-3/4}c_m(t)$.
First the **unselected** mean square in the interval satisfies
$$
   \mathbb E_{|i-i_*|\le H}|Y_i-S_M(t_i)|^2
        \ll_\epsilon M^{-1/2+\epsilon}+T^{-c_\nu}                    \tag{3}
$$
for some $c_\nu>0$. Indeed the second derivative of $h t_i+v i$
has size $\asymp |h|/T^2$ on the interval. The second derivative
bound, on any subinterval $I'$ and for every linear twist $v$, gives
$$
   H^{-1}\left|\sum_{i\in I'}e^{2\pi i(h t_i+v i)}\right|
       \ll \sqrt{|h|}/T+T/(H\sqrt{|h|})\qquad(h\ne0).
$$
Use the common cutoff $Q=\lfloor T^{1+\nu}\rfloor$ in the four
truncations. The normalized squared error is $O_\epsilon(T^{-\nu+\epsilon})$.
Expanding the remaining square as in
[the discrete off-diagonal proof](torus-hardy-grid.md#frequencies-and-the-discrete-off-diagonal)
costs $O_\epsilon(M^{-1/2+\epsilon})$ on the diagonal, and off it
$$
   \ll_\epsilon T^{-1}Q^{3/4+\epsilon}+(T/H)Q^{1/4+\epsilon}.
$$
Both terms save a fixed power of $T$. This verifies (3).
By the size of $D$, the selected $L^2$ error is $O(R^{-6+o(1)})$.

Now for $p=2\lceil\log\log R\rceil$ the first $p$ moments of $S_M$
on $D$ match those of its independent squarefree phase model to
absolute error $O(T^{-1/8})$. The same absolute error holds for a
product of at most $p$ cosine factors with indices at most $M$.
In fact every nonzero signed radical sum in these expansions has size
$$
   \ge(p\sqrt M)^{-(2^p-1)}
     =T^{-o(1)}
$$
by the algebraic norm, because
$2^p\log(p\sqrt M)=O((\log R)^{1+2\log 2})=o(\log T)$.
All such sums are at most $p\sqrt M=T^{o(1)}$.
The [interval expansion of the gates](torus-hardy-shared-chain.md#selecting-a-shrinking-union-of-angular-intervals)
on the prefix through $i_*+H$, intersected with our interval,
has coefficient sum $O(8000^{2l}\log^2(2i_*))=R^{o(1)}$.
The second derivative estimate costs $T^{-1/4-\nu+o(1)}$
per nonzero frequency, while the total absolute coefficients of the
powers cost at most $(C M^{1/4})^p=T^{o(1)}$. Zero modes give
exactly the model averages.

The [phase norm estimate](torus-hardy-moments.md#the-comparison-series)
therefore gives $\mathbb E_D|S_M|^p\le\exp(O(p\log(2p)))$. For all
real $y,z$,
$$
  |\mathcal T_U(y)-z|\le |y-z|+|z|\mathbf1_{|z|>U/2}.
$$
Indeed if $|y|>U$ but $|z|\le U/2$, then $|z|\le|y-z|$.
Thus replacing $\mathcal T_U(Y_i)$ by $S_M(t_i)$ costs at most
$$
 O(R^{-6+o(1)})+(2/U)^{p-1}\exp(O(p\log(2p)))=R^{-6+o(1)}
$$
in selected first absolute mean. Pairing with $c_m$ gives (1) by
the same order-two phase estimate and harmonic orthogonality.

There is also a polynomial-scale version for a fixed threshold
$U=R^\eta$, $\eta>0$. Take a fixed even $p\ge4$ with
$\eta(p-1)>6$ and $s=\lceil(C-1)\log_{400} R\rceil$ so $T\asymp R^C$.
For sufficiently large $C=C(\eta,\nu)$, the bound in (3) still yields
$O(R^{-6+o(1)})$ in selected $L^2$. The radical and coefficient
losses in the last estimate have exponents $O(2^p+p)$ in $R$,
independent of $C$. Taking $C$ larger again makes the total error
$O(R^{-10})$, sufficient for (1) and (2).

## The size of the operator

For each $j$ we have, uniformly for $1\le a\le2$,
$$
   \frac{\sqrt N}{\log(2N)}
           \ll\mathbb E_D |K_j(i)|\ll\sqrt N .                        \tag{4}
$$
To see this, transfer the second and fourth moments to independent
squarefree phases with absolute error $o(1)$ as above. The second
moment there is $2\sum_{m\le N} c_m(t_j)^2\asymp N$.
For the lower bound pair $m,4m$ with $N/8<m\le N/4$.
The functions $\cos(2\pi u-3\pi/4)$ and
$\cos(4\pi u-3\pi/4)$ have no common zero, giving a uniform positive
lower bound on their sum of squares. Each centered squarefree
$d$ block of the kernel has absolute norm at most $2\sqrt{N/d}$.
Independence across $d$ gives fourth moment $O((N\log(2N))^2)$.
Interpolate the second moment between the first and fourth for the
lower bound in (4), and use Cauchy–Schwarz for the upper bound.

In particular the supremum over all inputs of absolute size at most
one is reached by $\operatorname{sgn}K_j(i)$ and grows as
$N^{1/2+o(1)}$. These test inputs are arbitrary and need not be
valid disk readings. Equation (2) reduces Hardy to a signed average
of **bounded-by-$R^{o(1)}$ true readings** against this explicit
kernel, at the [adaptive roots](torus-hardy-exceptions.md) only.
For $a=1$, uniform subpower control of that average would suffice
by the maximum transfer on those roots, and Hardy implies the same
control by (2). The size estimate (4) precludes concluding this by
the triangle inequality. It does not decide the signed estimate.
