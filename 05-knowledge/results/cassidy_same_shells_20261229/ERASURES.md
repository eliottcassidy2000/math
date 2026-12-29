# Recovering the arithmetic from bounded shell measurements

**PROVED.** For each dyadic $1\le M\le R$, all $r_2(m)$ on $[M/2,2M]$ can be read from $O(R\sqrt M)$ weighted physical counts of magnitude at most $C\sqrt{\log(2M)}$. Replace every larger reading by zero **without flagging its location**. Even with arbitrary further corruption at $cR$ sites, least absolute deviations followed by rounding recovers the integers exactly, for fixed $c>0$ and sufficiently large $R$. These weighted counts differ from the raw disk samples at [angular returns](../cassidy_concentration_20261229/RETURN.md).

## Physical readings

Put $e(x)=\exp(2\pi ix)$ and use the negative Fourier sign. Fix real smooth $g$ supported in $(1/4,4)$ and equal to one on $[1/2,2]$. At $5R\le t\le6R$ use
$$
 f_t(x)=g(|x|^2/M)|x|^{-3/2}e(t|x|),\qquad x\in\mathbb R^2,\quad f_t(0)=0.
$$
For fixed $0<\sigma<1$ take the following finite weighted count in $4R<\sqrt n<7R$:
$$
 U_M(t)=\sum_{\substack{n\ge1\\|\sqrt n-t|\le R^\sigma/\sqrt M}}
        r_2(n)\widehat f_t(\sqrt n,0).
$$
The weight is $2\pi\int_0^\infty g(s^2/M)s^{-1/2}e(ts)J_0(2\pi s\sqrt n)\,ds$
by the [angular integral](https://dlmf.nist.gov/10.9.E1). For every fixed $A>0$,
$$
 U_M(t)=\sum_{M/4<m<4M} g(m/M)r_2(m)m^{-3/4}e(t\sqrt m)+O_{A,\sigma}(R^{-A}).
 \tag{1}
$$

Periodize the smooth compactly supported $f_t$ on the square lattice and evaluate its absolutely convergent Fourier series at the origin. The two full sums are exactly equal. To truncate, at $0\le v=|y|\le R/2$ integrate first in the radius. The radial phase derivative is at least $t-v$. After $s=\sqrt M u$ the radial measure $s^{-1/2}ds$ supplies $M^{1/4}$ and the bound is $O_B(M^{1/4}(R\sqrt M)^{-B})$ for every $B$. For $v>R/2$ use the [fixed-order Bessel expansion with remainder](https://dlmf.nist.gov/10.17#i) through $B$ terms. Each sign of its term of order $j$ gives, by radial integration by parts, at most
$$
 C_{B,D} M^{1/4}(v\sqrt M)^{-1/2-j}
                    (1+\sqrt M|t\pm v|)^{-D},\qquad 0\le j<B.
$$
The remainder costs $O_B(M^{1/4}(v\sqrt M)^{-1/2-B})$. Sum over lattice sites. There are $O(R^2)$ in $v\le12R$, and outside the kept shell the decay factor is $O(R^{-\sigma D})$. Beyond $12R$ use $|t\pm v|\gg v$ and dyadic annuli. Taking $B,D$ large proves (1), including the omitted origin.

## An erasure estimate for arbitrary coefficients

Sample at $t_j=j/(16\sqrt M)$ in $[5R,6R]$, with $J$ sites. Write $I=\{m\in\mathbb N:M/4<m<4M\}$, $T_{jm}=e(t_j\sqrt m)$ and $B=T/\sqrt J$. Then
$$
 \|B^*B-\mathrm{Id}\|\ll \sqrt M\log(2M)/R=o(1).
 \tag{2}
$$
Indeed the off-diagonal geometric sum after division by $J$ is $O(\sqrt M/(R|m-n|))$ since the phase increments are below $1/2$ in absolute value. Sum absolute values by rows.

For every subset $E$ of $k$ sites,
$$
 \boxed{\displaystyle
 \|B_E\|^2\ll \frac{\sqrt M\log(2R)}R+\left(\frac{k}R\right)^{2/3}.}
 \tag{3}
$$
Here $B_E$ consists of the indicated rows and norms are Euclidean operator norms. Take $\|z\|_2=1$. The [Gram argument](../cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale) gives
$$
 \#\{j: |(Tz)_j|\ge V\}\ll M V^{-2}+R M^{3/2}V^{-6}.
 \tag{4}
$$
It uses only the coefficient norm. Insert a smooth majorant equal to one on $[1/4,4]$ in the Gram kernel there. On an interval of length $D$, align the phases of $l$ selected values. Cauchy–Schwarz and the two kernel bounds there give
$l^2V^2\ll lM+l^2 M^{1/4}\sqrt D$.
Take $D=c_1 V^4/\sqrt M$ with $c_1$ small and sum over $O(1+R/D)$ intervals. Thus the $j$-th largest squared magnitude is at most
$C(M/j+R^{1/3}\sqrt M\,j^{-1/3})$.
Sum through $k$ and divide by $J\asymp R\sqrt M$ to obtain (3). This controls even a set chosen after seeing all the coefficients.

## Why hidden damage is correctable

For $a_m=g(m/M)r_2(m)m^{-3/4}$ one has
$\|a\|_2^2\ll M^{-1/2}\log(2M)$. For $b(n)=r_2(n)/4$, [Gaussian factorization](../cassidy_tournament_20261229/MASK.md) gives $b(n)^2\le(b*b)(n)$ with Dirichlet convolution. At split prime powers $(j+1)^2\le\binom{j+3}3$, and at inert and ramified primes it is immediate. Now $\sum_{n\le x}b(n)\ll x$ by counting the disk in a square, so $\sum_{n\le x}(b*b)(n)\ll x\log(2x)$ by summing over the first divisor.

By (1) and (4) the number of measurements above $C\sqrt{\log(2M)}$ in modulus is
$$
                     O(\sqrt M/C^2+R/C^6).                       \tag{5}
$$
Choose fixed $\kappa>0$ so small that every set of at most $\kappa R$ rows has $\|B_E\|^2\le1/4$ for large $R$. By (2), for any unit $z$, at least half the squared norm of $Bz$ remains off its largest $\lfloor\kappa R\rfloor$ entries. On that remainder each entry is $O((\kappa R)^{-1/2})$. Therefore
$$
 \|Bz\|_1\gg\sqrt{\kappa R},\qquad
 \|(Bz)_E\|_1\le 2\sqrt{|E|}.
$$
Choose $c>0$ sufficiently small relative to $\kappa$ and then $C$ sufficiently large that (5) is at most $cR$. For every $|E|\le 2cR$ we have, by homogeneity,
$$
 \|(Tz)_{E^c}\|_1-\|(Tz)_E\|_1\gg\sqrt{JR}\,\|z\|_2 .             \tag{6}
$$
Let $u$ be the bounded list after replacements and any further $cR$ corruptions. Minimize $\|Tx-u\|_1$ over complex vectors $x$. A minimum exists by (2). On good sites the discrepancy of $a$ costs $O_A(JR^{-A})$ in total, and on damaged sites changing $a$ to $x$ can save at most $\|(T(x-a))_E\|_1$. By (6) any minimizer has
$$
                   \|x-a\|_2\ll_A \sqrt{J/R}\,R^{-A}.
$$
Thus for $M/2\le m\le2M$, rounding $m^{3/4}\Re x_m$ gives exactly $r_2(m)$. Uniform measurement or fit tolerance $R^{-3}$ per site also suffices. Forming the $O(R^{3/2})$ measurements summed over dyadic $M\le R$ can use many more individual jumps. The damage guarantee concerns readings after formation.

## An explicit 160th moment on the bounded data

Let $G$ be the uncorrupted sites below the cutoff (now retaining the mask), $u_G$ their readings. Use $\phi,w$ and $Y_p$ from [the fixed-order transfer](BANDS.md). Define the linear continuation
$$
 W_M(s)=\sum_{m\in I}\phi(m/M)e(s\sqrt m)
       \left[(B_G^*B_G)^{-1}B_G^*u_G/\sqrt J\right]_m .
$$
For large $R$ the inverse has norm at most two by (2), (3), (5). One can even choose $C$ large enough that $\|\mathrm{Id}-B_G^*B_G\|\le3/14$ by those same estimates. The specific fraction has no intrinsic role. Equation (1) now gives $W_M(s)=S_M(s)+O_A(R^{-A})$ uniformly for real $s$, for every fixed $A$, absorbing the $O(\sqrt M)$ evaluation norm by increasing $A$ in (1).

As a result **all 160 factors** of the original moment, including the contribution from its largest peaks, can be replaced by these continuations from bounded readings:
$$
 \sum_{M\le R}\sqrt M\int w(s/R)|W_M(s)|^{160}\,ds
                =Y_{160}(R)+O_A(R^{-A}).
$$
Use the trivial polynomial bound and factor the difference of powers. As throughout, $M$ runs over powers of two. [The angular test](PHASE.md) makes the $O(R^{1+2\delta})$ budget here equivalent to its one-sided shell budget. Formula (1) uses the same lattice for both sides and does not require any external arithmetic list. The original, unflagged version can use the rounded coefficients directly.

## What still prevents a proof by contraction

**PROVED obstruction to a norm-only argument.** Take $M$ dyadic comparable to $R^{9/10}$ in the unresolved region. Consider the nonnegative comparison vector
$$
       a'_m=g(m/M)m^{-3/4}\big(1+\cos(2\pi R\sqrt m)\big),
$$
choosing $g\ge0$. Use $Ta'$ as input. By the [exponent pair estimate in the proof of (7)](BANDS.md#how-large-the-remaining-budget-can-be-with-current-inputs) with smooth weights, each term after expanding the cosine costs
$O_\epsilon(R^{2/9+\epsilon}M^{-1/4})=o(1)$
uniformly on $[5R,6R]$. The three arguments are $t,t-R,t+R$, all comparable to $R$. Thus **nothing gets erased**. The fit recovers $a'$ exactly. On $|s-R|\le c_2/\sqrt M$ the translated negative phase becomes nearly constant, contributing real part $\gg M^{1/4}$ to the continuation for sufficiently small $c_2$. The other two terms are $o(1)$ by the same bound. Positivity and nonvanishing of $\phi$ on a subinterval give the lower bound. The single band costs $\gg M^{40}$ in the 160th test.

These artificial data have no certificate as physical disk counts. The example isolates a precise failure: uniform conditioning, small bounded readings and positive coefficients together do not control the large power of the evaluation map. The missing input must use more of the arithmetic of the measurements. The proof of exact recovery alone does not establish the middle-band moment.
