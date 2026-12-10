# Erdős #50: a sharp prime cutoff at the finite-derivative scale

**PROVED:** A sharp logarithmic large-deviation law for the discarded prime tail, and an equivalent finite-prime test for a candidate derivative. **OPEN:** Whether the test ever returns a finite positive value.

## 1. Model and sharp tail

Take independent selectors $B_p$ with $\mathbb P(B_p=1)=1/p$. Set $a_p=-\log(1-1/p)$, $S=\sum_p a_p B_p$, and $R_P=\sum_{p>P}a_p B_p$. The sum converges a.s. because $\sum_p a_p/p<\infty$. The limiting law in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50) is that of $Z=e^{-S}$: the finite-prime models follow from CRT, and the discarded logarithmic mean, both for integers sampled in $[1,N]$ and in the independent model, is bounded by $\sum_{p>P}a_p/p$. The law is nonatomic. Indeed distinct finite selections yield distinct rational products: the largest prime in their symmetric difference contributes a nonzero valuation after common factors are canceled. The largest single prefix atom is $\prod_{p\le P}(1-1/p)\to0$, and convolution with the independent tail cannot increase it. This also justifies using either CDF endpoint convention.

Put $L=\log P$, $\ell=\log L$. For every fixed $C>0$,
$$
\boxed{\displaystyle
\lim_{P\to\infty}\frac{\log\mathbb P\{R_P\ge C L/(P\ell)\}}{L}=-2C .}
$$
The same limit holds if $C$ is replaced by any $C_P\to C>0$, by monotonicity.

**Upper.** The prime number theorem, or its Chebyshev upper bound here, gives $\sum_{p>P}p^{-2}\ll1/(P L)$ by dyadic summation. For $0<d<2$ use the tilt $t=dP\ell$. Since $a_p\le(1+O(P^{-1}))/P$ for $p>P$,
$$
\log\mathbb E e^{tR_P}
\le\sum_{p>P}(e^{t a_p}-1)/p
\le t L^{d+o(1)}\sum_{p>P}a_p/p
\ll \ell L^{d-1+o(1)}=o(L).
$$
The inequalities apply to finite tails and hence by monotone convergence to the whole tail. Chernoff gives a limsup at most $-dC$; let $d\uparrow2$.

**Lower.** Fix $\rho>0$ and use only primes in $(P,(1+\rho)P]$. The prime number theorem gives $m\asymp_\rho P/L$ opportunities; each succeeds with probability at least $q=1/((1+\rho)P)$ and contributes at least $q$. Coupling from below with $\mathrm{Bin}(m,q)$, use exactly $k=\lceil (1+\rho) C L/\ell\rceil$ successes, enough to reach the threshold. Since $k=o(m)$, $mq\asymp_\rho L^{-1}$, and $\log k=(1+o(1))\ell$,
$$
\log\left[\binom{m}{k}q^k(1-q)^{m-k}\right]
=-k\big(\log k+\ell+O_\rho(1)\big)+O(k^2/m+\log(k+1))
=-2(1+\rho)C L+o(L).
$$
Let $\rho\downarrow0$. This lower mechanism is a crowd of primes close to the cutoff, not a single unusually large term. One logarithmic cost is from the small mean $mq$, the other from $k!$.

**Marked version.** For vectors $v_p$ of norm at most one, the same upper exponent bounds the norm of the marked tail. For fixed unit marks on reduced residue classes of a fixed modulus, the scalar exponent is attained: in the lower-bound block, demand $k$ hits in a single reduced residue class, using the prime number theorem in that progression, and no other hits in the block (independent cost $1-O_\rho(1/L)$). Use $(1+\varepsilon)k$, rounded upward, to allow cancellation by the independent later tail. Its expected norm is $O_\rho(1/(PL))=o(L/(P\ell))$, so by Markov its norm is below the spare budget with probability $1-o(1)$. Let $\varepsilon,\rho\downarrow0$. This does not assert a lower bound for arbitrary bounded marks (all marks could be zero).

## 2. The cutoff for an $o(h)$ distributional error

Take $h\downarrow0$, $H=\log(1/h)$, $J=\log H$. Choose $y=o(h)$ with $\log(h/y)=o(H)$, e.g. $y=h/\sqrt J$. At
$$
P=P(h)=\left\lceil\frac{A H}{yJ}\right\rceil
$$
for fixed $A>0$, we have $\log P\sim H$, $\log\log P\sim J$ and $Py(\log\log P)/\log P\to A$. Hence in the scalar model
$$
\mathbb P(R_P>y)=h^{\,2A+o(1)} .
$$
The strict inequality has the same exponent by sandwiching with $C\pm\epsilon$. In particular $A>1/2$ gives $o(h)$; $A<1/2$ fails for an $o(h)$ *tail-probability bound*. No claim is made at $A=1/2$, or of optimality for other approximation methods. For the example $y=h/\sqrt J$, the cutoff is of order $h^{-1}H/\sqrt J$, while the interval uncertainty is $o(h)$. This is a different scale from logarithmic-spike asymptotics such as the [local totient estimates of Tenenbaum and Toulmonde](https://tenenb.perso.math.cnrs.fr/PPP/EulerLocal.pdf).

## 3. Exact finite tests for an interior point $x$

Fix $A>1/2$, $y=y(h)$ as above, and put $Z_P=\prod_{p\le P}(1-1/p)^{B_p}$. In the coupling,
$$
0\le Z_P-Z=Z_P(1-e^{-R_P})\le R_P .
$$
For an interval $(a,b]$, its mass for $Z$ is bracketed by the finite masses of $(a+y,b]$ and $(a,b+y]$, with additive errors at most $\mathbb P(R_P>y)=o(h)$. In particular $f'(x)=d$ for a finite $d$ if and only if **all four** finite probabilities, divided by $h$, tend to $d$:
- Right: $Z_P\in(x+y,x+h]$, and $Z_P\in(x,x+h+y]$.
- Left: $Z_P\in(x-h+y,x]$, and $Z_P\in(x-h,x+y]$.

Sufficiency is the bracket. For necessity, on the same good coupling event, any finite interval mass is itself bracketed by infinite-law intervals with endpoints shifted by at most $y$. The existence of the two-sided derivative at $x$ evaluates all such lengths $h+O(y)$ to $dh+o(h)$, including intervals crossing $x$. The guard at the shared center cannot simply be dropped: the finite prefix law is atomic even when the full law is not.

For a selected set $D\subseteq\{p:p\le P\}$, the product location is the rational $\prod_{p\in D}(p-1)/p$, and its mass is the integer $\prod_{p\le P,\,p\notin D}(p-1)$ divided by $\prod_{p\le P}p$. Thus on rational grids the tests are finite weighted subset-product counts with exact integer arithmetic. One may restrict $h$ to $1/j$ (choose rational $y$ asymptotic to $h/\sqrt J$ there): monotonicity sandwiches the true one-sided increments between successive scales of ratio tending to one. This reduction is not an efficient enumeration claim or a conclusion about the value of the four limits.

**Hostile checks:** an argument using only first moments gives a much larger cutoff for $o(h)$; the short-band binomial lower bound prevents a Chernoff improvement of the leading constant below $1/2$ for this coupling. Logarithmic collision laws and Haar-almost-sure dimension estimates do not establish the four finite tests at an individual $x$. The remaining problem is arithmetic landing at width $h$ with the explicit finite weights above.
