# Hardy from one adjacent convolution ratio

**PROVED reduction with a cited analytic input.** Use the
[shared tournament returns](torus-hardy-grid.md) and the circle
filter $LF(x)=\sum_{q\in Q}\epsilon_q F(qx)/q$, where
$Q=(1,80,2000,20^4)$ and $\epsilon=(1,-1,-1,1)$. Here $T$ is a
large dyadic **radius**, unrelated to the angular period. Define
$$
 b(n)=\sum_{q\in Q}\epsilon_q r_2(n/q),\qquad
 a_n=b(n)n^{-3/4},\quad \mu=\sum_{1\le n\le T} a_n\delta_{\sqrt n},
 \quad h=1/(4T),\quad B_h=h^{-1}\mathbf1_{[0,h]} .
$$
The signed ordered representation count $r_2$ is zero on
nonintegers. Write $\delta_x$ for a point mass. Set
$$
 \sigma=\mu*(\delta_0-\delta_h)*B_h,\qquad
 E_k=h\|\sigma^{*k}\|_2^2,\qquad R_k=E_{k+1}/E_k .
$$

Choose **any** particular integer function $k(T)\to\infty$, however
slowly. The following three conditions are equivalent.

1. Hardy's circle conjecture, equivalently the disk estimate on the
   intersection of the two angular return sets.
2. $R_{k(T)}\ll_\epsilon T^\epsilon$ for every $\epsilon>0$.
3. $E_k\ll_{k,\epsilon} T^\epsilon$ for arbitrarily large fixed
   $k$ and all $\epsilon>0$.

The same equivalence holds for a second choice of $\sigma$ obtained
by subtracting a continuous density instead of differencing the bins,
as proved below. We first locate the **OPEN** terms of condition 2
for the adjacent bins.

## An exact signed pair test at unbounded order

Let $F_k=\sigma^{*k}*B_h$ and
$$
 C_k(z)=\int F_k(y)F_k(y+z)\,dy\ \big/\ \|\sigma^{*k}\|_2^2,
 \qquad J_k(z)=2C_k(z)-C_k(z+h)-C_k(z-h).
$$
Then $|C_k|\le1$ by Cauchy–Schwarz and averaging, and expansion gives
$$
 R_k=J_k(0)\sum_n a_n^2
       +2\sum_{m<n}a_ma_n J_k(\sqrt n-\sqrt m).                     \tag{1}
$$
All the order dependence is now in a single normalized autocorrelation.
The diagonal is $O(1)$ uniformly in $k$ by
$r_2(n)\le4\tau(n)\ll_\eta n^\eta$.

**Uniform deletion.** In (1) one may omit the diagonal and *any*
$T^{o(1)}$ unit intervals of gaps, chosen even after seeing $F_k$.
The cost is $T^{o(1)}$ uniformly for all orders. Indeed
$c_i=\sum_{i\le\sqrt n<i+1}|a_n|\ll_\eta i^{-1/2+2\eta}$ for
integers $i\ge1$. Each unit gap interval requires at most three
differences between bin indices. Their absolute weighted sum is at
most $3\sum_i c_i^2\ll_\eta T^{2\eta}$ by Cauchy–Schwarz.
Consequently **only an upper bound** $O_\epsilon(T^\epsilon)$ for
the remaining signed sum at $k(T)$ is required. This does not permit
replacing $J_k$ by its absolute value. The omitted intervals
refer to two-index gaps, whereas the crowded
[near resonances](../05-knowledge/results/gauss_circle_odd_star_20261207/RESONANCE.md)
are between two entire tuples. The autocorrelation has retained the
latter.

**Deleting all square-root resonant shifts at once.** Also omit
every pair with $\|z^2-\theta\|_{\mathbb R/\mathbb Z}\le w$,
$z=\sqrt n-\sqrt m$, for any fixed or adaptively chosen
$\theta\in[0,1)$ and $0<w\le 1/2$. The absolute cost is at most
$$
             O_\eta(T^\eta(1+w\sqrt T))
$$
uniformly in $k$. Indeed $z^2=n+m-2\sqrt{mn}$. For $p=mn\le T^2$
the condition puts $2\sqrt p$ within $w$ of $l-\theta$ for some
integer $2\le l\le 2T+2$. This leaves $O(1+lw)$ possible $p$
for each $l$, with $p\asymp l^2$. All factorizations together
weigh $O_\eta(p^{-3/4+\eta/2})$ by the divisor bound.
Use $|J_k|\le4$ and sum
$T^\eta\sum_{l\le 2T+2}l^{-3/2}(1+lw)$.
In particular $w=T^{-1/2}$ costs only $T^{o(1)}$ even at
$T^{o(1)}$ different target classes. At $\theta=0$ this includes
the $h$-neighborhoods of **all** $\sqrt l$ with $0\le l\le T$.
This removes a family of resonant pair shifts at the actual bin
scale without claiming the analogous removal for whole tuple gaps.

More precisely, if $R_k\ge T^\beta$ for fixed $\beta>0$ on a
subsequence, partition $z^2\bmod1$ into $\lceil\sqrt T\rceil$
equal intervals. At least $T^{\beta-o(1)}$ distinct intervals
must have **positive** net signed off-diagonal contribution.
Indeed each interval costs at most $T^{o(1)}$ uniformly in $k$
and the diagonal is bounded. A power-sized failure cannot
concentrate in a subpower number of these residue classes.

## Why one ratio suffices

Use $\widehat f(s)=\int e^{2\pi i s y} f(y)\,dy$ and
$\operatorname{sinc}(u)=\sin(u)/u$ with its continuous value at zero.
By Plancherel,
$$
 E_k=h\int_{\mathbb R}|\widehat\sigma(s)|^{2k}ds,\qquad
 |\widehat\sigma(s)|=|\widehat\mu(s)|\,2|\sin(\pi hs)|
                                      |\operatorname{sinc}(\pi hs)|.
$$
The powers are finite and nonzero. By Cauchy–Schwarz $R_k$ increases
weakly with $k$. Since the centers are separated by at least
$1/(2\sqrt T)>2h$, $E_1=2\sum_n a_n^2\asymp1$. Thus condition 2
implies 3 by $E_m\le E_1R_{k(T)}^{m-1}$ for each fixed $m$ and
all sufficiently large $T$. This uses no uniformity of a fixed-order
implied constant in a growing order.

For 3 implies 1, on $[T,2T]$ both trigonometric factors are bounded
below. We have $\sum|a_n|\ll T^{1/4}$ by dyadic summation from
$\sum_{n\le X}r_2(n)\ll X$, so
$|\widehat\mu'(s)|\ll T^{3/4}$. A maximum $M\ge2$ of
$|\widehat\mu|$ on that interval persists above $M/2$ on an
inward interval of length $\gg T^{-3/4}$. Therefore
$M\ll_k T^{7/(8k)} E_k^{1/(2k)}$. Taking arbitrarily large fixed
orders gives $M\ll_\epsilon T^\epsilon$.

For $P(x)=\#\{(u,v)\in\mathbb Z^2:u^2+v^2\le x\}-\pi x$,
[Popov (1.5)–(1.8)](https://doi.org/10.1070/IM8341)
at $x=qs^2$ with cutoff $\lfloor T/q\rfloor$ gives, for $s\ge1$,
$$
 \frac{LP(s^2)}{\sqrt s}=
 \frac1\pi\Re\left(e^{-3\pi i/4}\widehat\mu(s)\right)
 +O_\eta\left(T^\eta s^{-1/2}+s^{1/2+2\eta}T^{-1/2}\right).            \tag{2}
$$
The coefficient of index $n=qm$ uses exactly
$q^{-1}q^{1/4}m^{-3/4}=n^{-3/4}$. On the dyadic interval this
proves the required bound for $LP$. Invert the two factors by
summing $(80^i2000^j)^{-1}LP(80^i2000^j x)$ over $i,j\ge0$.
The initial bound $P(x)=O(\sqrt x)$ makes the rectangular boundary
terms vanish. This proves 1.


## Recovering both quadratures from Hardy

For 1 implies 2 it suffices to prove
$\|\widehat\sigma\|_\infty\ll_\epsilon T^\epsilon$, since
$R_k\le\|\widehat\sigma\|_\infty^2$ for **every** $k$.
One must recover the imaginary part as well. Put
$H_T(s)=\Re(e^{-3\pi i/4}\widehat\mu(s))$.
By Hardy and (2), for every fixed $c>0$ and $s\ge c/2$,
$$
 |H_T(s)|\ll_{\eta,c}
 T^\eta(1+s)^{2\eta}(1+\sqrt{s/T}).
$$
For $c/2\le s<1$ use the following direct bound.

For $0\le s\le2$ and fixed $q$, consider on $M\le |x|\le M'\le2M$
the sum of $|x|^{-3/2}\exp(2\pi i s\sqrt q |x|)$ over lattice points,
with $M\ge2$. Smooth the two edges over width one, costing
$O(M^{-1/2})$ in the sum and the corresponding integral by unit
squares. For strips of width below two this error already suffices.
For dual lattice vectors $l$ with $|l|>2s\sqrt q$ the phase
$s\sqrt q|x|-l\cdot x$ has gradient at least $|l|/2$.
Three integrations by parts using the gradient divided by its
squared length give a Fourier bound $O(M^{-1/2}|l|^{-3})$.
Indeed each differentiated factor of this vector field costs
$O_j(|l|^{-1}M^{-j})$ at order $j$. The edge terms have area $O(M)$
and amplitude $O(M^{-3/2})$ before the frequency factors, while
the interior has area $O(M^2)$ and gains $M^{-3}$. The remaining
nonzero $l$ are bounded in number and give $O_q(1)$ each, since
the angular integral is
$O((|l|r)^{-1/2})$ at radius $r$ and the radial integral then
costs $\int_M^{2M}dr/r$. This angular bound follows by cutting out
arcs of size $(|l|r)^{-1/2}$ at the two stationary points and
integrating by parts on the complement. By Poisson summation,
on summing dyadic annuli up to $\sqrt{T/q}$ the lattice sum differs
from the planar integral by $O_q(\log T)$. For $s\ge c/2$ the
integral is $O_c(1)$ by one radial integration by parts. This proves
the bounded-$s$ assertion.

For $s\ge c$ retain the positive frequencies smoothly. Take a smooth
function $\psi$ supported in $[-2,2]$ equal to one on $[-1,1]$.
For $0<\eta<1/4$, $D=T^\eta$, use the multiplier
$\mathbf1_{\xi>0}(\psi(\xi/(2\sqrt T))-\psi(\xi/D))$ on the
expansion in $\exp(2\pi i s\xi)$. The kernel $K$ has
$\|K\|_1\ll\log T$ and
$|K(u)|\ll_L D^{1-L}|u|^{-L}$ for $L\ge1$, by integrating the
multiplier by parts. For the first norm integrate the trivial
$O(\sqrt T)$ bound to $1/\sqrt T$, the $L=1$ bound to $1/D$,
and then the $L=2$ bound. On $H_T$, twice the projected sum is
$e^{-3\pi i/4}\widehat\mu(s)$ up to $O(D^{1/2})$ from
$n\le4D^2$. In the convolution the part $|u|\ge c/2$ costs
$O_{L,c}(T^{1/4}D^{1-L})$ by the trivial bound on $H_T$.
Choose $L$ large in terms of $\eta$. The remaining part gives
$$
 |\widehat\mu(s)|\ll_{\eta,c}
 (\log T)T^\eta(1+s)^{2\eta}(1+\sqrt{s/T}).
$$
Multiplication by the sinc factor, bounded by
$O(\min(1,T/s))$, leaves $O_\eta((\log T)T^{3\eta})$
uniformly for $s\ge c$. For $0\le s<c$ the sine factor
$O_c(1/T)$ absorbs the trivial bound. Negative $s$ follow by
conjugation of the real measure. Taking $\eta$ arbitrarily small
proves 2.

## Subtracting the planar density instead of differencing

Define
$$
 \gamma=2\pi(1-1/80)(1-1/2000)\,\mathbf1_{[1,\sqrt T]}(r)
           r^{-1/2}\,dr,\qquad
 \widetilde\sigma=(\mu-\gamma)*B_h.
$$
Then for $c=1/(2\sqrt{80\cdot2000})$ one has unconditionally
$$
 \sup_{|s|\le c}|\widehat\mu(s)-\widehat\gamma(s)|\ll1,\qquad
 |\widehat\gamma(s)|\ll 1/|s|\quad(s\ne0).
$$
For the first assertion all nonzero dual vectors in the annulus
argument have gradient at least $|l|/2$, so the errors sum
geometrically. In each polar integral change variables to
$r=\sqrt q |x|$. The coefficient $q^{-3/4}$ turns the radial
density into $2\pi q^{-1}r^{-1/2}$, with a bounded adjustment at
the lower endpoint. Summing with the four signs gives $\gamma$.
The second assertion follows by integration by parts.

This proves the same Hardy-to-supremum implication for
$\widetilde\sigma$. Its first energy is bounded since
$h\|\mu*B_h\|_2^2=\sum_n a_n^2$ and
$h\|\gamma*B_h\|_2^2\ll h\log T$. In the converse the transform
on $[T,2T]$ changes by $O(1/T)$ before multiplying by the sinc,
so the same maximum argument applies. Thus the full theorem holds
for this choice as well. The subtraction is substantive. Leaving
$\mu*B_h$ unchanged gives Fourier size $\gg T^{1/4}$ near zero
over width $\gg T^{-1/2}$, from the planar main term and the
derivative bound. Its energy for $k>3$ is at least a constant
times $T^{(k-3)/2}$ for fixed $k$ irrespective of Hardy.
