# Local shell recovery at any exceptional center

**PROVED with the Bessel expansion.** A radius window of length
$O(\sqrt M)$ about **any** $t_0\asymp R$ determines every integer
$r_2(m)$ with $m\le M$, for $1\le M\le 2R$. The input is the
signed physical shell measure in the window. On the
[adaptive return mesh](torus-hardy-exceptions.md), for
$M\le R^{1-\eta}$ a fixed number of extra moments per gap suffices.
This includes the whole [middle range](../05-knowledge/results/cassidy_concentration_20261229/MIXED.md)
for each fixed order, with a moment budget depending on that order.

The guarantee applies at an exceptional root even if every other
exceptional root is far away. It uses surrounding physical data,
including ordinary roots. Recovery at this scale using only the
four-count readings at exceptional indices is **OPEN**.
This is a local alternative to the
[large-block recovery](torus-hardy-recovery.md), with different inputs.
It does not require dilating the radius to $R^4$ to reach $m\le 2R$.

## A filtered Poisson identity

Write $e(u)=\exp(2\pi i u)$ and take
$Q=(1,80,2000,160000)$ with signs $\epsilon=(1,-1,-1,1)$.
Use
$$
   A(x)=\sum_{q\in Q}\frac{\epsilon_q}q N(qx),\quad
   c=\sum_{q\in Q}\epsilon_q,\quad
   b(n)=\sum_{q\in Q}\epsilon_q r_2(n/q),
$$
with zero on nonintegral inputs and $N$ the closed disk count.
Here $c=0$. The derivation also works with $Q=(1)$ and its single
positive sign, in which case $c=1$ and the known area term below
must be subtracted.

Take a fixed smooth real nonnegative $\psi$ supported in $(-1,1)$
with integral one. Write $\widehat\psi(v)=\int\psi(u)e(-vu)\,du$.
For $H=C\sqrt M$ with $C$ sufficiently large and fixed put
$$
 f_m(t)=t^{-1/2}\psi((t-t_0)/H)e(-t\sqrt m),\qquad
 z_m=\frac{e(1/8)}H\int f_m(t)\,[dA(t^2)-2\pi c t\,dt],
        \qquad 1\le m\le4M.
$$
Use positive $t$ throughout, and take integer $M$.
The window stays at radius comparable to $R$ for large $R$.
On applying planar Poisson summation to the smooth annular
test $q^{-1}f_m(|x|/\sqrt q)$, the change of variables cancels
$q^{-1}$ and gives dual radii $\sqrt{qn}$. The angular integral
is [DLMF 10.9.1](https://dlmf.nist.gov/10.9#E1).
Thus the integral defining $z_m$, before multiplication by
$e(1/8)/H$, is exactly
$$
     2\pi\sum_{n\ge1}b(n)\int t f_m(t) J_0(2\pi t\sqrt n)\,dt .
$$
All shell positions in the input are physical jumps at
$t=\sqrt{k/q}$. The summation on the right uses the **same**
$r_2$ at the dual integers.

Use [DLMF 10.17.3](https://dlmf.nist.gov/10.17#E3) through
the first correction. Uniformly on the window,
$$
 2\pi t^{1/2}J_0(2\pi t\sqrt n)
   =2n^{-1/4}\cos(2\pi t\sqrt n-\pi/4)
      +c_1t^{-1}n^{-3/4}\sin(2\pi t\sqrt n-\pi/4)
      +O(t^{-2}n^{-5/4})
$$
for a fixed real $c_1$. The remainder sums to $O(R^{-2})$
in $z_m$. The first correction costs $O(R^{-1})$. Indeed its
integral after division by $H$ is bounded, for any fixed $K$,
by a constant times
$$
 R^{-1} n^{-3/4}\sum_{\pm}(1+H|\sqrt m\pm\sqrt n|)^{-K}
$$
by integration by parts, since $H/R$ stays bounded. For $n\le8M$
the frequencies after scaling by $H$ have gaps bounded below
and $|b(n)| n^{-3/4}=O(1)$ by the divisor bound. For $n>8M$
both gaps are $\gg\sqrt n$, so the remaining series is bounded
for $K\ge4$.

## Inverting a finite matrix with a guard band

Put $a_n=b(n)n^{-1/4}$ and define for $1\le m\le4M$, $n\ge1$
$$
 G_{mn}=
   e(t_0(\sqrt n-\sqrt m))\widehat\psi(H(\sqrt m-\sqrt n))
   +i e(-t_0(\sqrt n+\sqrt m))\widehat\psi(H(\sqrt m+\sqrt n)).
$$
The computation gives $z_m=\sum_n G_{mn}a_n+O(R^{-1})$.
The second term of $G$ keeps the negative frequencies. Dropping
them without a uniform error estimate could compromise rounding.

On the first $4M$ indices let $G_0$ be the square section. For
each fixed $p\ge2$, increasing $C$ if necessary gives
$$
 \sup_{m\le4M}\sum_{n\le4M}
   |(G_0-I)_{mn}|(1+|m-n|)^p\le 1/2 .
$$
Indeed $H|\sqrt m-\sqrt n|\ge C|m-n|/4$ there and the sum
frequency has the same lower bound off the diagonal, and is
at least $2C$ on it. Use rapid Fourier decay.
This weighted row norm is submultiplicative by the triangle
inequality. Hence $G_0^{-1}$ has weighted row norm at most two.

Let $w_m=\sum_{n>4M}G_{mn}a_n$. Uniformly in $m\le4M$,
$|w_m|=O_p(C^{-p})$. For $m\le2M$ it is
$O_p(C^{-p} M^{-p})$. In fact $|a_n|=O(1)$, the frequencies
up to $8M$ have scaled gaps $\gg C|n-m|$, and those beyond
$8M$ have scaled gaps $\gg C\sqrt{Mn}$. Use decay of order
$2p+4$. For $m\le M$ the weighted inverse estimate applied to
the two parts of $w$ now gives
$$
 \boxed{(G_0^{-1}z)_m=b(m)m^{-1/4}
                     +O_p(C^{-p}M^{-p})+O(R^{-1}).}
$$
The constants in the first error can be taken independent
of $C\ge1$ once the inverse norm is at most two.
Fix $p=3$ and then $C$ sufficiently large. Multiply by $m^{1/4}$
and round the real part to recover $b(m)$ for all $m\le M$.
The rounding survives errors of size $o(M^{-1/4})$ in the
maximum norm on the input vector $z$. Separate telescoping in
the two dilation factors yields
$$
       r_2(m)=\sum_{80^a2000^b\mid m,\ a,b\ge0}
                b(m/(80^a2000^b)).
$$
This is stable recovery from weighted shell sums, without any
sparsity hypothesis on the coefficient vector.

## How much extra information between shared returns?

Write $x_j=t_j^2=(\delta j)^{4/3}$. Cover the window by consecutive
intervals $(x_j,x_{j'}]$ of the [selected mesh](../05-knowledge/results/cassidy_concentration_20261229/RETURN.md),
extending by neighboring dyadic blocks if needed. Their lengths
are $\le R^{1/2+o(1)}$. For each overlapping cell take
$$
    I_{j,\ell}=\int_{(x_j,x_{j'}]}(x-x_j)^\ell\,dA(x),
                       \qquad 0\le\ell\le k.
$$
The zeroth moment is determined by the adjacent four-count
readings $A(x_j)=x_j^{1/4}Y_j$. The extra moments are finite
signed sums over the same physical annuli. They retain information
about the positions of the shells inside each gap.

Replace $f_m(\sqrt x)$ on each cell by its Taylor polynomial in
$x-x_j$ through degree $k$. By differentiating $\sqrt x$ and the
smooth factors, the derivative of order $k+1$ is bounded by
$$
       O_k\left(R^{-1/2}(\sqrt M/R)^{k+1}\right)
$$
for $m\le4M$. The total variation of $dA(x)$ on these cells is
at most $R^{1+o(1)}H$ by the shell divisor bound. After division
by $H$ the error in $z$ is therefore at most
$$
     R^{1/2+o(1)}(\sqrt{M/R})^{k+1}
$$
for fixed $k$. If $M\le R^{1-\eta}$ with fixed $0<\eta<1$,
it suffices to use $k+1>3/(2\eta)$. This makes the error
$o(M^{-1/4})$. At the upper end $M\asymp R$ this fixed-order
argument requires the full shell sums or a finer input mesh.
There is no assertion that the zeroth moments alone determine
the higher moments. The method uses $O(R^{1/2}\sqrt M+1)$
mesh gaps by the spacing of the original grid.

## Why a much shorter window is dangerous

**PROVED limitation for bounded integer spectral arrays.**
Take a large integer $N\asymp R$ and $t_*=2a\sqrt N$ for an
integer $a\asymp\sqrt N$. There is a shared root $t_0$ within
$R^{-1/2+o(1)}$ of $t_*$ by the same mesh estimate. For any fixed
$0<\sigma<1/2$ and $B>0$, there are two distinct nonnegative
integer coefficient lists supported on $N,\ldots,N+k$, with
$k$ and coefficient bounds depending only on $\sigma,B$, whose
leading waves $\sum_n c_n n^{-1/4}e(t\sqrt n)$ differ by
$O(R^{-B})$ throughout $|t-t_0|\le\sqrt N R^{-\sigma}$.
The analogous statement with exponent $-3/4$ also holds.

Indeed take the two parts of the signed binomial difference
$(-1)^h\binom{k}{h}$ at $n=N+h$. At integer $h$ subtract
the integer $ah$ in the phase. For $0\le u\le k$ the derivative
of $t\sqrt{N+u}-au$ has size $O_k(R^{-\sigma}+R^{-1/2})$,
and its derivative of order $r\ge2$ has size $O_r(R^{3/2-r})$.
With $\gamma=\min(\sigma,1/4)$ these are $O_k(R^{-r\gamma})$
through order $k$. The product rule bounds the $k$th derivative
of $(N+u)^{-1/4}e(t\sqrt{N+u}-au)$ by
$O_k(R^{-1/4-k\gamma})$. Integrate this derivative over the
unit $k$-cube at the sum of its coordinates to evaluate the
finite difference up to sign. Taking $k$ sufficiently large
proves the claim. The real parts obey the same bound.

These arrays are not claimed to be lattice coefficients and the
center is not asserted to be exceptional. They show why stable
recovery on a much shorter window requires more than integrality
and bounded coefficient size. Even perfect recovery of the actual
$r_2$ still leaves the task of bounding its weighted sum at the
central phase.

## Erasing the central peak

One may choose $\psi$ supported in $(1/2,1)$ throughout. Thus
even the central half of the window and the entire left-hand
side are unnecessary. In addition, any $G$ mesh gaps in the
remaining window can be suppressed in the physical sum for $z$
at a cost $O(R^{o(1)}G/H)$ in maximum norm. Each gap contains
at most $R^{1/2+o(1)}$ shell mass in total variation and the
test amplitude is $O(R^{-1/2})$. Consequently one may ignore
$G\le M^{1/4}R^{-\nu}$ gaps for any fixed $\nu>0$, chosen
even after seeing the readings. This does not require each
omitted region to be contiguous. The deterministic area term
when $c=1$ is still subtracted using the entire window.

For example, at threshold $R^\alpha$ the balancing cutoff
$M\asymp R^{1-2\alpha}$ makes the elementary high-frequency
bound $(R/M)^{1/2}$ of that order. On this scale one can erase
$R^{\alpha+o(1)}$ mesh gaps whenever $0<\alpha<1/6$, as
$1/4-\alpha/2>\alpha$. Thus a single cluster of the minimum
persistence size suggested by adjacent changes can have no
effect on the recovered integers. This explains why integer
recovery alone need not detect the contribution of such a peak.
It gives no upper bound on the number of genuine peaks.

**Keeping just the lowest gap moments at exceptional roots.**
If moments through degree $d$ are kept on the $G$ exceptional
gaps, the Taylor estimate improves their cost to
$$
   \ll_{d} R^{o(1)}(G/H)(M/R)^{(d+1)/2}.
$$
Hence at the same cutoff the rounding survives whenever
$G\le R^{1/4+(d+1/2)\alpha-\nu}$. In particular let the
exceptional gaps be those whose left or right endpoint has
$|Y_j|\ge R^\alpha$. The [peak estimate](torus-hardy-peaks.md)
over a bounded number of comparable dyadic blocks gives
$$
 G\le R^{o(1)}
 \left(R^{1/2-2\alpha}+R^{3/2-(2+b_*)\alpha}\right),
 \qquad b_*=\frac{871936}{94971}.
$$
Each endpoint is incident to at most two mesh gaps. For $d=0$
the two exponent inequalities are strict provided
$$
       \alpha>\max\left(\frac1{10},
                  \frac{5/4}{5/2+b_*}\right).
$$
For example, at $\alpha=0.11$ we need only the original
four-count readings on **all** gaps touching such a peak.
The extra moments are needed elsewhere in the window. This is
a recovery statement for each fixed $\alpha$ satisfying the
strict inequalities, with $0<\alpha<1/2$. It does not bound
the omitted high-moment contribution of those roots.
