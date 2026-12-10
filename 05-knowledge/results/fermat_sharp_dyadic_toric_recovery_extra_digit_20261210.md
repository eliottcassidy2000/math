# The extra dyadic precision is sharp in rank two

In the [split toric Tate recovery theorem](fermat_higher_rank_toric_tate_recovery_horizon_20261210.md), let $a$ be the largest Smith exponent of the fixed valuation matrix $N$ and let $r$ be the desired number of unit digits. The odd-prime bound $R=a+r$ cannot generally be lowered; at $p=2$ and $r\ge3$, the extra digit $R=a+r+1$ is genuinely needed even in rank two. Here are explicit symmetric period models with positive definite valuation matrix, initialized using the split toric setup of [Mumford](https://www.numdam.org/item/?id=CM_1972__24_3_239_0).

Let the residue characteristic of the base be different from the coefficient prime $p$, with at least $p^r$ roots of unity in the residue-unit group. Fix a uniformizer $\pi$ and a root of unity $\zeta$ of order $p^r$. In rank two use $N=p^a I_2$. To specify a unit matrix $U$ over $\mathbf Z/p^r$, take the symmetric period matrix with entries $\pi^{p^a\delta_{ij}}\zeta^{U_{ij}}$. Off-diagonal valuations are zero and the valuation pairing is positive definite. We use the polarized Kummer comparison criterion from the recovery theorem: at a depth $R>a$ the two period models match exactly when their valuation and unit matrices are congruent at that depth by the same matrix $A$.

## 1. Odd $p$: losing one digit gives at least $p$ distinct full types

Take $r\ge2$, $U=I_2$ and $A_j=(1+jp^{r-1})I_2$ for $j\bmod p$. Set $U_j=A_j U A_j^T$. Since $A_j N A_j^T\equiv N\bmod p^{a+r-1}$, all these models match at $R=a+r-1$. Yet an exact integral isometry of $N$ is orthogonal for $I_2$ and consequently fixes each scalar unit form. The $p$ matrices $U_j\equiv(1+2j p^{r-1})I_2\bmod p^r$ are distinct because $2$ is a unit. Thus there are $p$ distinct full unit orbits hidden one step below the general bound. Taking residue-unit exponent $b=r$ gives their first distinguishing level exactly $a+r$, by the upper bound.

## 2. At two: the off-diagonal unit detects a missed digit

Take $p=2$, $r\ge3$, and
$$U=J=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
U'=(1+2^{r-1})J,\qquad A=\operatorname{diag}(1+2^{r-1},1).$$
Here $A U A^T=U'$ and
$$A N A^T-N=2^a(2^r+2^{2r-2})\operatorname{diag}(1,0),$$
which vanishes modulo $2^{a+r}$. Thus the polarized models match at precision $a+r$.

However $U$ and $U'$ are not in the same $O(N,\mathbf Z_2)$ orbit modulo $2^r$. An orthogonal $2\times2$ matrix over $\mathbf Z_2$ has columns $(c,d)$ and $\epsilon(-d,c)$ with $\epsilon=\pm1$ and $c^2+d^2=1$. This follows from the two-by-two inverse formula and determinant $\pm1$. The diagonal entries of its transform of $J$ are $\pm2cd$; for both to vanish modulo $2^r$, one of $c,d$ must be divisible by $2^{r-1}$ since the other is a unit. The off-diagonal entry is then $\epsilon(c^2-d^2)$, congruent to $\pm1\bmod 2^r$. This cannot equal $1+2^{r-1}$ for $r\ge3$. By the recovery theorem the two models are distinguished at depth $a+r+1$, so that is the first distinguishing level. The obstruction requires rank two: the off-diagonal label changes one digit earlier than the change of the squared monodromy diagonal.

For a concrete base, take the unramified quadratic extension of $\mathbf Q_3$, coefficient $p=2$, and $r=3$. Its residue cardinality is $9$, so the residue-unit group has order eight. The two unit forms are $J$ and $5J$; their first difference is at precision $a+4$, although they match through $a+3$. More generally the unramified extension of $\mathbf Q_3$ of degree $2^{r-2}$ has residue size $3^{2^{r-2}}$ and valuation $v_2(Q-1)=r$ by the elementary lifting-the-exponent identity.

The examples are local split toric models. They are not a global equal-height construction in dimension two or an absolute shtuka. They show that the one extra dyadic digit in the higher-rank recovery theorem is not merely a loss in the square-root proof.
