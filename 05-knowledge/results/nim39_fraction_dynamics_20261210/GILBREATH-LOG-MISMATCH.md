# A logarithmic mismatch count from local averaging and zero density

**PROVED, unconditional.** Write $p_0=3,p_1=5,\ldots$ for the odd primes,
$c_i=\chi_4(p_i)$ for their signs and $b_i=(p_{i+1}-p_i)/2\bmod 2$.
For each fixed $0<\delta<1$, uniformly in $1\le P\le N^{1-\delta}$,
$$
 \#\{0\le i<N-P:b_i\ne b_{i+P}\}\gg_\delta\log N .
$$
The same lower bound holds for the number of bit substitutions needed
to match any $P$-periodic template. In fact there is a constant $C>1$
such that every sufficiently large $[X,CX]$ contains a mismatching pair
of gaps, all four endpoints inside the interval, for **each**
$P\le X^{1-\delta}$. The threshold for $X$ may depend on $\delta$.

The [Gaussian two-spectrum proof](../../../research/gilbreath_half_gap_phase_defects_many_mismatches_20261214.md)
gives $\gg_\delta\log N/(\log\log N)^2$ unconditionally.
The [fixed-ratio prime-rank proof](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md)
already gives the logarithm when the supremum $\alpha$ of the real parts
of nontrivial $L(s,\chi_4)$ zeros is attained. We use that result when
$\alpha=1/2$. The new case below works for every $\alpha>1/2$, including
a supremum of one. Two changes matter. Average over full periods
**inside each of many short prime-value intervals**. Then use zero
density to limit the number of modes which require exact cancellation.

## The stronger local statement off the critical line

For $1/2<s<1$ put
$$
 d(s)=
 \begin{cases}
 3(1-s)/(2-s), & s\le 3/4,\\
 3(1-s)/(3s-1), & 3/4<s\le4/5,\\
 2(1-s), & s>4/5 .
 \end{cases}
$$
Set $d(1)=0$ and interpret $1/0$ as infinity. The fixed-modulus
zero-density bounds of Montgomery, Huxley and Jutila give
$O_{s,\nu}(T^{d(s)+\nu})$ zeros with real part at least $s$ and
$|\Im\rho|\le T$ for each $\nu>0$, for both $L(s,\chi_4)$ and
$\zeta(s)$. Take moduli 4 and 1 respectively in
[Richert, *Lectures on Sieve Methods*, (6.10)](https://www.math.utoledo.edu/~codenth/Spring_13/3200/NT-books/Lectures_on_Sieve_Methods-Richert.pdf#page=89).

**PROVED if $\alpha>1/2$.** Fix $1\le b<1/d(\alpha)$, $\epsilon>0$
and $0<\delta<1$. Write
$$
 L=\log X,\qquad K=L^b,\qquad w=L/K,\qquad
 I_X=[Xe^{-w},Xe^w].
$$
Every sign template of period $Q\le X^{1-\delta}$ has more than
$X^{\alpha-\epsilon}$ errors on the consecutive primes in $I_X$,
for all sufficiently large $X$. In particular there is a half-gap
mismatch in $I_X$ for each $P\le X^{1-\delta}/2$. Thus the two global
bounds improve to $\gg_{\delta,b}(\log N)^b$ in this case. For example,
$\alpha=3/4$ permits every $b<5/3$, and $\alpha=1$ permits every fixed
$b\ge1$. There is no assumption about the rightmost zeta zeros.

### 1. A periodic fit would make the centered race almost constant

Suppose the sign fit has $E\le X^{\alpha-\epsilon}$ errors. We can take
$\epsilon$ arbitrarily small by weakening this assumption. Set
$$
 A(x)=\sum_{p\le x}\chi_4(p),\qquad \Pi(x)=\#\{3\le p\le x:p\text{ prime}\},
 \qquad R(x)=A(x)-m\Pi(x)
$$
where $m$ is the mean of one template period. Use the standard
$A(x)\ll x^\alpha\log^2(2x)$ from the truncated explicit formula
and partial summation, or the trivial bound at $\alpha=1$.
Take an exact multiple of $Q$ ranks starting at the first prime of
$I_X$, omitting fewer than $Q$ ranks at its end. There are
$\asymp Xw/L$ ranks here. Summing the true signs, with at most $2E$
error, gives
$$
 |m|\le X^{\alpha-1+o(1)},\qquad m=o(1).
$$
For the second assertion at $\alpha=1$ use the prime number theorem
for both classes modulo four over that interval. Here and below,
[Thorner and Zaman, Theorem 1.1 and Remarks 1.2–1.3](https://arxiv.org/pdf/2108.10878#page=2)
suffice for fixed moduli and intervals of length $\gg X^{7/12+\eta}$
with fixed $\eta>0$.

We claim that some constant $B$ and some fixed $\kappa>0$ satisfy
$$
 \frac1X\int_{Xe^{-w/2}}^{Xe^{w/2}} |R(x)-B|\,dx\ll X^{\alpha-\kappa}.
 \tag{1}
$$
The unknown intercept and the shape of the first template period
are unrestricted. Here are the details that make (1) local.

Choose $0<a<\min(\delta/4,1/10,\alpha-1/2)$ and $T=X^a$.
On $[X/3,3X]$ take the low-frequency part
$$
 U(x)=-\sum_{|\Im\rho|\le T}\frac{x^\rho}{\rho}
$$
over the nontrivial zeros of $L(s,\chi_4)$ with multiplicities.
For $\theta_\chi(x)=\sum_{p\le x}\chi_4(p)\log p$,
$$
 \left(\frac1X\int_{X/3}^{3X}|\theta_\chi(x)-U(x)|^2dx\right)^{1/2}
 \le X^{\alpha-a/2+o(1)}.
 \tag{2}
$$
Indeed in the explicit formula for $\psi_\chi$ a unit ordinate bin in
$V<|\Im\rho|\le2V$ has coefficient mass $O(\log(2V)/V)$ after
factoring out $X^\alpha$. In the normalized integral, two terms
from bins $i,j$ have kernel $O(1/(1+|i-j|))$ by integrating the
power of $x/X$. The squared norm for that band is therefore
$O(X^{2\alpha}\log^3(2V)/V)$. Sum the norms over dyadic $V\ge T$.
This also gives $L^2$ convergence to the usual explicit formula,
valid away from prime powers. The elementary prime-power correction
$O(X^{1/2}\log^2 X)$ fits (2). See the
[unit-strip count and explicit formula, §§11.7–11.8](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf#page=5).

Replace $\theta_\chi$ by $U$ in the partial summation expression for
$A$ on $[X/3,3X]$, keeping the integration constant. This gives a
function $F$ with $F'(x)=U'(x)/\log x$ and with the same error bound
(2) for $A-F$. In detail, the variable terms of the error are
$(\theta_\chi-U)(x)/\log x$ and the integral of $(\theta_\chi-U)(t)/
(t\log^2t)$ from $X/3$ to $x$. Cauchy–Schwarz controls the latter.
The zero count gives $|F'|\le X^{\alpha-1+a+o(1)}$.

Cover the interval in (1) with adjacent bins having integer endpoints
and lengths $\asymp H=X^{1-2a}$, staying within $I_X$. Use half-open bins
$[u,v)$. Within each bin the variation of $F-m\Pi$ is at most
$X^{\alpha-a+o(1)}$, by the derivative estimate and $|m|(H+1)$ up to
an absolute factor. Each bin contains $\asymp H/L\gg Q$ primes by the
short-interval theorem above. Select the first whole number of complete
periods there, dropping fewer than $Q$ final primes. On these ranks
$R(p)$ is a fixed constant plus a periodic function of the rank, up to
$2E$ uniformly. This follows by summing the sign fit from the same
initial rank of $I_X$ each time. Thus its average on the selected primes
is one common $B$ up to $2E$, independent of the bin.

To transfer this average to $x$-measure, each selected prime $p$ has
$[p,p+1)$ in its bin, disjoint from the other such pieces, and $R$ is
constant on this piece. Consequently throughout the bin
$$
 |F(x)-m\Pi(x)-B|
 \ll E+X^{\alpha-a+o(1)}+\frac{L}{H}\int_u^v|A(t)-F(t)|\,dt .
$$
Integrate over the bins, sum, and use (2) and Cauchy–Schwarz. This proves
(1) with any $0<\kappa<\min(\epsilon,a/2)$.

### 2. A compact filter contradicts (1)

Choose $s_0\in(1/2,\alpha)$ with $b\,d(s_0)<1$ by left continuity.
Choose a fixed nontrivial zero $\rho_*=\beta+i\gamma$ of $L(s,\chi_4)$
with $\beta>\max(s_0,\alpha-\kappa/2)$. Put $n=\lfloor L\rfloor$.
Choose a smooth nonnegative density $\varphi$ supported on $[-1/8,1/8]$,
write $\Phi(z)=\int e^{zt}\varphi(t)\,dt$ and let $g$ be the $n$-fold
convolution of $K\varphi(Kt)$ with itself. Then
$\operatorname{supp} g\subset[-w/8,w/8]$ and its Laplace transform is
$\Phi(z/K)^n$.

Take a sufficiently large fixed $C_0$. Form the polynomial
$$
 B_*(s)=\prod_r\frac{s-r}{\rho_*-r},
$$
using the pole 1 and every distinct nontrivial zero of the two functions
with $\Re r\ge s_0$ and $|\Im r-\gamma|\le C_0K$, except $\rho_*$.
By zero density the degree $D$ is $O(L^{1-\xi})$ for some $\xi>0$.
Indeed choose $\nu>0$ with $b(d(s_0)+\nu)<1$.
Each denominator stays bounded away from zero by local discreteness
at the fixed $\rho_*$. The coefficient absolute sum in powers of
$s-\rho_*$ is $\exp(O(D))$ or smaller.

Test against
$$
 f(y)=B_*(-\partial_y)\big(e^{-\rho_* y}g(y-L)\big),\qquad
 W(s)=\int f(y)e^{sy}dy
     =B_*(s)e^{(s-\rho_*)L}\Phi((s-\rho_*)/K)^n .
$$
For derivatives of $g$ up to order $D+1<n$, differentiate distinct
convolution factors once each. Their $L^1$ derivative norms are $O(K)$
and one untouched density has supremum $O(K)$. Hence throughout the
support $|f|+|f'|\le X^{-\beta+o(1)}$, since $D\log K=o(L)$.

The support lies strictly inside the interval of (1) in log coordinates.
Integrating by parts with $R-B$ gives
$$
 \sum_{p\ {\rm odd}}(\chi_4(p)-m)\log p\, f(\log p)
 =-\int (R(x)-B)\,\frac{f(\log x)+(\log x)f'(\log x)}x\,dx
 =o(1).
$$
The strict inequality $\beta>1/2$ makes the prime powers negligible
even with the $X^{o(1)}$ derivative costs. Thus the same holds for
$\sum_j\Lambda(j)(\chi_4(j)-m) f(\log j)$.

On the other hand the [zeta explicit formula, §10.1](https://dms.umontreal.ca/~andrew/Courses/Chapter10.pdf#page=1)
and its [character version, §11.8](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf#page=5)
evaluate that sum as
$$
 -\sum_{\rho_\chi} W(\rho_\chi)
 +m\sum_{\rho_\zeta} W(\rho_\zeta)-mW(1)+o(1).
$$
This follows by partial integration in $y$ against $\psi(e^y)$ and
$\psi_\chi(e^y)$. Their elementary terms apart from the pole are
$O(1+|y|)$ here. The same dyadic $L^2$ convergence as in (2) justifies
termwise testing on this compact support for each $X$.

For the nearby zeros with $\Re\rho<s_0$, each term is
$O(X^{s_0-\beta+o(1)})$, since $|B_*(\rho)|\le\exp(O(D\log(2K)))$
and $|\Phi((\rho-\rho_*)/K)|^n\le e^{n/(8K)}$. There are
$O(K\log(2K))$ such terms. For $t=|\Im\rho-\gamma|>C_0K$ take $C_0$
so large that rapid Fourier decay uniformly on $|\Re z|\le1$ gives
$$
 |\Phi((\rho-\rho_*)/K)|\le e^{-4}(1+t/K)^{-3}.
$$
The polynomial costs at most $\exp(O(D\log(2K)))(1+t/K)^D$.
Since $D=o(n)$, this tail sums to $o(1)$ even with the factor
$e^L$ and the unit-strip zero counts. The pole vanishes. All that
remains is
$$
 -\operatorname{mult}_{\chi}(\rho_*)+
 m\operatorname{mult}_{\zeta}(\rho_*)+o(1),
$$
bounded away from zero since $W(\rho_*)=1$ and $m=o(1)$. This
contradicts (1), proving the local assertion.

## Return to gap bits

If all compared half-gap bits at shift $P$ agree on a block, the sign
ratio over any $P$ adjacent gaps is the same by
$c_{i+1}/c_i=(-1)^{b_i}$. The signs are therefore $2P$-periodic on the
block. This contradicts the local sign bound at $\alpha>1/2$ and the
[attained-edge theorem](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md)
at $\alpha=1/2$. In the latter case its allowed periods extend to a
fixed small multiple of $X/\log X$. The fixed-ratio conclusion follows
in both cases, reducing $\delta$ slightly to absorb the factor two.

For the global counts, work in the log-coordinate band
$[(1-\delta/2)\log N,(1-\delta/4)\log N]$. The primes there lie among
the first $N$ for large $N$, and throughout the band
$2P\le X^{1-\delta/4}$. Pack disjoint intervals of the required width,
leaving gaps between them. There are $\gg_\delta\log N$ for fixed ratio
and $\gg_{\delta,b}(\log N)^b$ for width $2(\log X)^{1-b}$.
Every interval contributes a distinct mismatched pair and forces an
edit inside itself for any periodic template of that period.

For dyadic $P$, these are odd sites at row $P$ of the integer half-gap
triangle. For arbitrary $P$ they are shift defects on the top tape.
Neither conclusion forces a specified winner path to pay at these sites.
