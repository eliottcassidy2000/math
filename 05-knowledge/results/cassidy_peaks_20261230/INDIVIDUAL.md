# An individual peak forces a coprime pair of physical and spectral labels

**PROVED reduction.** Fix a common parameter $X=t\sqrt M$. A spectral divisor $d$ changes $M$ to $M/d$ while a physical divisor $h$ changes $M$ to $Mh$. They preserve $X$ and move the two radii in opposite directions. These changes allow a simultaneous sieve of the two $r_2$ weights at a single peak. No averaging over the radius or selection of a moment order is needed.

At full Hardy strength one may require $m$ squarefree on the spectral side, $n$ fourth-power-free on the physical side and $(m,n)=1$. For peaks exceeding $(t/M)^{1/18}$ by a power one can make $n$ cube-free as well. Above $(t/M)^{1/6}$ by a power one can insist that $mn$ be squarefree. The peak inference below is for a weighted maximum at fixed $X$, with an explicit error term for an arbitrary band. The remaining signed estimate is **OPEN**.

## Common dilation parameter

Use the cutoff $\phi$ and $e$ of [the mixed moment argument](../cassidy_concentration_20261229/MIXED.md). Here $X\ge2$ denotes the common parameter, distinct from squared radius. For real $V>0$ put
$$
 t_V=X/\sqrt V,\qquad H_V=X/V,\qquad W_V=H_V/\sqrt{t_V}=X^{1/2} V^{-3/4}.
$$
Use $g=r_2/4$, $\psi(v)=v^{-3/4}\phi(v)$, a smooth $\zeta$ supported in $[1/2,2]$ equal to one on $[3/4,3/2]$, and
$$
 \mathcal K(s)=\int_0^\infty \phi(u^2)e(-su/2)\,du/u .
$$
Define
$$
\begin{aligned}
 S(M)&=4M^{-3/4}\sum_{m\ge1}g(m)\psi(m/M)e(X\sqrt{m/M}),\\
 U(Q)&=4e(1/8)t_Q^{-1/2}\sum_{n\ge1}g(n)
    \mathcal K((n-t_Q^2)/H_Q)\zeta(n/t_Q^2).
\end{aligned}
$$
For $1\le M\le X^{2/3}$ we have
$$
 S(M)=U(M)+O_\epsilon(X^{-1/2+\epsilon}).
$$
This follows from [the physical Poisson expansion, equation (2)](../cassidy_near_zero_20261229/ARITH.md) with $R=t_M$, $\tau=1$. The additional cutoff is harmless since $t_M^2/H_M=X$ and $\mathcal K$ is Schwartz.

Fix $L=10^8$. For $k\in\{2,3,4\}$ define $C_k(M,Q)$ by expanding $S(M)\overline{U(Q)}$ and retaining pairs satisfying
$$
 (m,n)=1,\qquad m\ \text{squarefree},\qquad n\ \text{$k$-free},
 \qquad p\mid mn\ \Longrightarrow\ p>L.
$$
Thus at $k=2$ each contributing prime splits in the Gaussian integers and occurs once in the whole product. Its weight there is exactly $g(m)g(n)=2^{\omega(mn)}$. The method adapts the [spectral sieve on whole products](../../../research/torus-hardy-coprime.md) to two different summation kernels and unequal dilation costs.

Set $\sigma=(4/k-1)/3$ and define
$$
 A=\max\left(1,\sup_{1\le M\le X^{2/3}}\frac{|S(M)|}{W_M^\sigma}\right),
 \quad B=\max\left(1,\sup_{\substack{1\le Q\le X^{2/3}\\1/2\le M\le Q}}
 \frac{|C_k(M,Q)|}{(W_M W_Q)^\sigma}\right).
$$
For every $\epsilon>0$ we have
$$
 B\ll_\epsilon X^\epsilon A^2,\qquad A^2\ll_\epsilon X^\epsilon B. \tag{1}
$$
More precisely, at every $1\le M\le X^{2/3}$,
$$
 \frac{|S(M)|^2}{W_M^{2\sigma}}
 \ll_\epsilon X^\epsilon
 \left(A+\max_{\substack{1\le d\le 2M,\ 1\le h\le W_M^{4/3}\\ d,h\ {\rm integers}}}
 \frac{|C_k(M/d,Mh)|}{(W_{M/d}W_{Mh})^\sigma}\right).        \tag{2}
$$
When $k=4$, Hardy's bound for the circle is therefore equivalent to $B\ll_\epsilon X^\epsilon$ for every $\epsilon>0$. Indeed the convolution in [MIXED, equation (3)](../cassidy_concentration_20261229/MIXED.md) applies at all real $M$ in this range. In reverse, sum the dyadic bands at fixed $t$ through the largest dyadic $M\le t$, using $X=t\sqrt M$ separately for each band. The sum has smooth cutoff $\chi(m/M)$, whose normalized truncation error is $O_\epsilon(t^\epsilon)$ by averaging the truncated Hardy–Voronoi formula between $M$ and $2M$.

At $t=M^{41/40}$ the three thresholds $W_M^\sigma$ for $k=4,3,2$ respectively are $1,M^{1/720},M^{1/240}$. In every case the physical shifts satisfy $h\le M^{1/60}$. For a weighted maximum of size $\ge X^\eta$ with fixed $\eta>0$, choosing $\epsilon<\eta$ makes the $A$ term negligible. For an arbitrary large value the same inference requires its normalized square to dominate $X^\epsilon A$.

## Two variable inversion

Write
$$
 G_p(z)=\sum_{i\ge0} g(p^i)z^i=\frac1{(1-z)(1-\chi_{-4}(p)z)}.
$$
This uses the Gaussian divisor identity. For $p\le L$ put $P_p(z,w)=1$. Otherwise put
$$
 P_p(z,w)=1+g(p)z+\sum_{j=1}^{k-1}g(p^j)w^j .
$$
Let $c_+$ and $c_-$ be jointly multiplicative on pairs, with local series
$$
 \left(\frac{P_p(z,w)}{G_p(z)G_p(w)}\right)^{\pm1}.
$$
If $F(M,Q)=S(M)\overline{U(Q)}$, coefficient multiplication gives
$$
 C_k(M,Q)=\sum_{d,h}c_+(d,h)d^{-3/4}h^{-1/4} F(M/d,Qh).
$$
The inverse formula interchanges $C_k,F$ and uses $c_-$. The identities are finite since $d\le 2M$ and $h\le2t_Q^2$. In particular both $n/t_Q^2$ and $(n-t_Q^2)/H_Q$ transform exactly under $n\mapsto hn$.

After division by $(W_MW_Q)^\sigma$ the costs are $d^{-a}h^{-b}$ with
$$
 a=3(1-\sigma)/4=1-1/k,\qquad b=(1+3\sigma)/4=1/k .
$$
For either kernel $c$ we have
$$
 \sum_{d,h\le2X^2}|c(d,h)|d^{-a}h^{-b}\ll_\epsilon X^\epsilon.     \tag{3}
$$
Indeed for $p>L$ the difference of either local series from one involves only monomials divisible by $z^2,w^k$ or $zw$. The absolute geometric expansions converge uniformly even at $|z|,|w|\le p^{-1/4}$, since $\sum_{j\ge1}(j+1)p^{-j/4}<1/4$ and $g(p^j)\le j+1$. Thus the nonconstant part at $(p^{-a},p^{-b})$ has absolute norm $O(1/p)$ by $2a\ge1$, $kb=a+b=1$. Increasing both exponents by any positive amount gives a convergent product. At the finitely many other primes the series are products of $G_p$ or their polynomial reciprocals.

Uniformly for a fixed physical label $n\le 2X^2$, imposing its coprimality and the spectral restrictions on $S(M)$ costs at most $O_\epsilon(X^\epsilon A W_M^\sigma)$. To see this use the single-variable quotient $(1+g(p)z)/G_p(z)$ except at primes dividing $n$ or at most $L$, where the quotient is $1/G_p(z)$. The extra absolute norm is $O_\epsilon(n^\epsilon)$ by the divisor bound. The argument of (3) applies in one variable since $2a\ge1$, and $1/2\le M<1$ costs $O(1)$ trivially. Hence either $D=F$ or $D=C_k$ satisfies
$$
 |D(M,Q')|\ll_\epsilon X^\epsilon A W_M^\sigma
 t_{Q'}^{-1/2}\sum_{n\asymp t_{Q'}^2}
 (1+|n-t_{Q'}^2|/H_{Q'})^{-10} .                            \tag{4}
$$
Here $1/2\le M\le X^{2/3}$ and $1\le Q'\le 2X^2$, with the summation restricted to the support of $\zeta$.

For $Qh\le X^{2/3}$, (3) bounds the normalized direct sum by $O_\epsilon(X^\epsilon A^2)$ and the inverse sum at $Q=M$ by the maximum in (2) times $O_\epsilon(X^\epsilon)$. For $Qh>X^{2/3}$ and $h\le H_Q$, the normalized bound (4) is $O_\epsilon(X^\epsilon A W_{Qh}^{1-\sigma})=O_\epsilon(X^\epsilon A)$. This proves the same error after (3). At $k=4$ it also works for $h>H_Q$, since then $t_{Qh}^{-1/2}\ll1$ and $\sigma=0$. It remains to justify the narrow physical intervals at $k=2,3$.

## The narrow physical intervals

Let $T=t_Q$ and $H=H_Q$ so $\sqrt T\le H\le T$. In (4) for $Q'=Qh$ multiply the physical label by $h$, calling the result $n$. The factor $h^{-1/4}t_{Qh}^{-1/2}$ is exactly $T^{-1/2}$. Thus to make the normalized contribution of all $h>H$ at most $O_\epsilon(X^\epsilon A)$, it suffices for both kernels to prove
$$
 \sum_{n\asymp T^2}
 (1+|n-T^2|/H)^{-10}
 \sum_{\substack{h\mid n\\h>H}}\ \sum_{d\le 2M}
      |c(d,h)|d^{-a}
 \ll_\epsilon X^\epsilon\sqrt T\,(H/\sqrt T)^\sigma .        \tag{5}
$$

Write $h=f u v^2 w^3$ according to the primes of exponent at least four, one, two and three respectively. Set
$$
 E(f)=\prod_{p^j\parallel f}\sum_{i\ge0}|c(p^i,p^j)|p^{-ai}.
$$
For either kernel
$$
 \sum_{\substack{f\le2X^2\\p\mid f\Rightarrow p^4\mid f}} E(f) f^{-1/4}
 \ll_\epsilon X^\epsilon,\qquad
 \sum_{d\le2M}|c(d,h)|d^{-a}
 \ll_\epsilon X^\epsilon E(f)u^{-a}
 \begin{cases}1& k=2,\\v^{-a}& k=3.\end{cases}             \tag{6}
$$
For the first estimate the local tail of $w$-degree at least four has absolute norm $O(p^{-1})$ at $(p^{-a},p^{-1/4})$ for $p>L$, by the same uniform geometric series and degree bound. Increase the latter exponent slightly for summability. For the second, primes outside $h$ contribute $O_\epsilon(X^\epsilon)$ by (3) with $h=1$. At a large prime with $1\le j<k$ the $w^j$ coefficient has positive $z$-degree, giving $O(p^{-a})$. The degrees $k\le j\le3$ cost $O(1)$ each. The fixed small primes and the divisor bound absorb the constants. This argument allows repeated prime powers in the inverse coefficients.

We use the following elementary counts for $Y\ge1$, on any interval of length $1\le J\le Y$ at height comparable to $Y^2$. The counts of integers with a divisor $r^2$ or $r^3$ with $r\asymp D$ are respectively at most
$$
 \ll J/D+\sqrt Y,\qquad \ll J/D^2+\sqrt Y .                  \tag{7}
$$
For $D\le\sqrt Y$ sum over $r$. For cubes with $D\ge\sqrt Y$, or squares with $D\ge Y^{3/4}$, the complementary factor is $O(\sqrt Y)$ and for each such factor the spacing between consecutive products is $\gg Y$, giving the claim. For squares in the middle range write $x\asymp Y^2$ for the interval center. We require $\|x/r^2\|\ll Y/D^2$. For $D\gg\sqrt Y$ choose an integer $N\asymp D/\sqrt Y$ with suitably small constant so this is $\le 1/(2N)$. Bounded $D/\sqrt Y$ is already trivial. The Fejér kernel divided by $N$ majorizes this condition up to an absolute constant. The second derivative test gives
$$
 \left|\sum_{r\asymp D}e(jx/r^2)\right|
 \ll \frac{\sqrt j\,Y}D+\frac{D^2}{\sqrt j\,Y}.
$$
Indeed the second derivative is comparable to $\lambda=jY^2/D^4$. For $\lambda\ge1$ use the trivial bound. Otherwise excise the intervals where the first derivative lies within $\sqrt\lambda/4$ of an integer. There are $O(1+D\lambda)$ intervals of length $O(\lambda^{-1/2})$, and the first derivative bound on each complementary interval costs $O(\lambda^{-1/2})$ by summation by parts with monotone phase increments. Thus the count is
$$
 \ll D/N+\sqrt N\,Y/D+D^2/(Y\sqrt N)\ll\sqrt Y.
$$
This proves (7).

Fix $f$ in (6) and divide $n$ by $f$. Write $Y=T/\sqrt f$, $J=H/f$, so $J\le Y$. If $J<1$, the Schwartz weight sums to $O(1)$, and the possible remaining divisors cost $O_\epsilon(X^\epsilon)$. Otherwise use intervals of length $J$ with the rapidly decreasing weights, all at height comparable to $Y^2$. We show that the weighted count on each such interval with $uv^2w^3>J$ is
$$
 \ll_\epsilon X^\epsilon\bigl(\sqrt Y+J^{(1+\sigma)/2}\bigr).       \tag{8}
$$

* For $k=2$ sort $v^2w^3\asymp B$ dyadically. The divisor $(vw)^2$ has root $\gg B^{1/3}$. The first estimate of (7), summed over root scales, bounds this count by $O_\epsilon(X^\epsilon(JB^{-1/3}+\sqrt Y))$. The factor $u^{-1/2}$ is $O(\min(1,(B/J)^{1/2}))$, so the first term costs at most $O(J^{2/3})$ apart from $X^\epsilon$.
* For $k=3$ sort $u,v,w$ into dyadic ranges of sizes $U,V,Z$. Apply (7) separately to $v^2$ and $w^3$. The count is $\ll\sqrt Y+J\min(V^{-1},Z^{-2})$. Multiply by $(UV)^{-2/3}$. Using $\min(V^{-1},Z^{-2})\le V^{-1/3}Z^{-4/3}$ and $UV^2 Z^3\gg J$ shows that the second term costs $O(J^{5/9})$.

All repetitions and dyadic decompositions cost $O_\epsilon(X^\epsilon)$ by the divisor bound, proving (8). Since $J\le Y$,
$$
 J^{(1+\sigma)/2}\le \sqrt Y\,(J/\sqrt Y)^\sigma,\qquad
 J/\sqrt Y=(H/\sqrt T) f^{-3/4}.
$$
Consequently (8) and also the bound for $J<1$ are $\ll_\epsilon X^\epsilon\sqrt T f^{-1/4}(H/\sqrt T)^\sigma$ since $f\le2T^2$. Summing via (6) proves (5). This handles all narrow intervals.

Combining the inverse formula with the Poisson error now gives (2), and the direct formula gives the first inequality of (1). Taking the supremum in (2) gives $A^2\ll_\epsilon X^\epsilon(B+A)$. Absorbing the linear term and decreasing the initial $\epsilon$ proves (1).

The unsolved step at $k=4$ is cancellation in $C_4$ uniform in the two radii at fixed $X$. In particular squarefree spectral labels and coprimality alone give no bound on the phases of the physical weights.
