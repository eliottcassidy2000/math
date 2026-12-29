# Two generations recover a sharp logarithm

**PROVED.** With the notation and hypotheses of [the one-sided shell argument](BLOCKS.md), one can save a full logarithm in (1). For either lattice,
$$
 \sup_{X\le t\le2X}|f(t)|
       \ll_\delta X^{1/4}+(1+\log X)B_X .
$$
For the divisor problem the corresponding bound is
$$
 \sup_{X\le t\le2X}|f(t)|
       \ll_\delta (1+\log X)(X^{1/4}+B_X).
$$
Consequently under the still **OPEN** estimate (5) of that note the resulting power of $\log X$ is reduced to $1/(1-\rho)$. The improvement works by passing a large negative second difference to both coarse neighbors.

## Counting the two parents of an odd index

Keep the coarse-grid proof of [the one-sided test](BLOCKS.md), using $M'=O(1)$ in the lattice cases. Thus $d_h\le B$ on the tested centers, with $B=B_X$ on lattices and $B=B_X+O(1)$ for divisors. Put
$$
    E=X^{1/4}(1+\sup_{[X/2,3X]}|M'|)+(k+1)B .
$$
On the stated coarse grid $d_H$ is bounded in absolute value by $O_\delta(E)$, as is $d_{H/2}$ one step down by (4).

Take $h\le H/4$ and $d_h(y)=-T<0$. There is a $4h$-center $p$ within $3h$ such that
$$
                    d_{4h}(p)\le -2T+10B .                      \tag{6}
$$

* If $y/h$ is even, then $d_{2h}(y)\le-2T+2B$. In a parent at spacing $4h$ it occurs with coefficient one or two. The remaining terms have total coefficient at most three. Either choice gives (6).
* If $y/h$ is odd, both $d_{2h}(y-h)$ and $d_{2h}(y+h)$ are at most $-T+3B$. Exactly one of those centers is divisible by $4h$. At that center the two values occur in the same parent with coefficients two and one, giving $d_{4h}\le-3T+10B$.

Putting $T_h(y)=[-d_h(y)]_+$ gives $T_h(y)\le5B+T_{4h}(p)/2$, also valid when $T_h(y)=0$ by choosing a nearest parent. For $h=2^{-j}H$ iteration gives
$$
               |d_h(y)|\le 10B+2^{-\lfloor j/2\rfloor} O_\delta(E)
$$
for centers in $[X-H,2X+H]$. Successive moves cost less than $H$ in total and all parent computations stay inside the tested region. In the midpoint interpolation each scale incurs at most half its absolute bound. Summing a geometric series and the $k$ copies of $5B$ costs $O_\delta(E)$ in total. The two estimates follow after interpolation to the continuum by monotonicity. In the conditional logarithmic recursion of [the shell argument](BLOCKS.md), $2\log m$ is now replaced by $\log m$.

## Why the logarithm can be necessary

**PROVED for abstract monotone staircases with bounded main-term derivative and the first mean (2).** Take $A_0(t)=\lfloor t\rfloor$ and $M(t)=t-1/2$. At dyadic scales $X$ growing by a factor at least 16, define
$$
            c=X+H/3,\qquad
            P(t)=L\left[\log\frac{H}{L+|t-c|}\right]_+ .
$$
Add $\lfloor P(\lfloor t\rfloor)\rfloor$ to the staircase at each such scale. Start sufficiently far out so the supports have gaps of length at least two. These perturbations are 1-Lipschitz before flooring, so the resulting count remains nondecreasing. Their areas are $O(LH)$ by integrating $\log(H/u)$ over $0<u<H$. Sampling at integer points costs at most another $O(H)$ by the Lipschitz bound. Thus the cumulative primitive error is $O(T^{3/4})$.

Every grid point of spacing $h\le H$ lies at distance at least $h/3$ from $c$, since $X$ is divisible by $H$ and $H/h$ is a power of two. At adjacent grid points the two denominators in $P$ have ratio at most four. Thus neighboring values differ by at most $L\log4+1$ after flooring. For dyadic integer $h>H$, all grid points are multiples of $H$ and the same bound follows from distance at least $H/3$. Hence $B_X=O(X^{1/4})$ at all sufficiently large dyadic scales, including those adjacent to a perturbation. A tested window can meet at most one perturbation and its scale must be comparable to the tested one.

At a nearest integer to $c$, the discrepancy has order $L\log(H/L)\asymp_\delta X^{1/4}\log X$. This shows the single logarithm is sharp in this model, even with absolute values in the shell test. It gives no lower bound of that size for lattice points or divisors.
