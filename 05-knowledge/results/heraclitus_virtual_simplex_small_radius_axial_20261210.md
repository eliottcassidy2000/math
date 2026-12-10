# The exact small-radius virtual-simplex diameter is axial

This complements [Weil's large-radius disjoint-ray theorem](https://github.com/eliottcassidy2000/math/commit/f19fc3ab9e32f6acce30936ceaacdc531b85ad56) at the opposite end of the same family. For $n=d+1\ge3$, let $C=a-(n-1)/(2n)$, where $a$ is the squared radius of the balls centered at the vertices of the unit-edge simplex. Set $M=n(n-1)/2$ and $\Delta=n/[2(n-1)]$. If
\[
                     0<C\le \frac{\Delta}{32M^{5/2}},
\]
the exact squared diameter of each closed nearest-center cell is
\[
           \left(\frac{\sqrt{M^{-1}+4C}-M^{-1/2}}{2}\right)^2.
\]
The only unordered maximizing pair consists of zero and the axial point on the radial boundary along the marked vertex. This is a fixed-cell result and does not locate the odd-dimensional unit-diameter cutoff.

## 1. Auxiliary polytope and its discrete diameter gap

Fix the marked index $i$; write $g_j=-v_j$ for $j\ne i$ with the simplex centered. In cone coordinates $x=\sum_{j\ne i}t_j g_j$, $t_j\ge0$, put $L(x)=\max_j t_j-\sum_jt_j/n$. The cell condition is $\|x\|^2+L(x)\le C$. Its scaling by $1/C$ is contained in $P=\{x:L(x)\le1,\ t\ge0\}$, with the scaled condition $C\|x\|^2+L(x)\le1$.

$P$ is the convex hull of zero and the points $z_A=\frac{n}{n-|A|}\sum_{j\in A}g_j$ over nonempty subsets of the $d$ rays. To see it, sort the coefficients of any point of $P$ and resolve it into nested layers $\delta_j\mathbf{1}_{A_j}$, $\delta_j\ge0$, where $|A_j|=j$. Its weight on $z_{A_j}$ is $\delta_j(1-j/n)$; these sum to $L(x)\le1$, with remaining weight on zero. Each stated point lies in $P$.

Let $A,B$ have sizes $p,q$ and overlap $m$, allowing the empty set. The simplex Gram matrix gives
\[
 \|z_A-z_B\|^2=\frac{n^2(p+q-2m)}{2(n-p)(n-q)}.
\]
For $V=z_{[d]}=n v_i$, the distance squared to zero is $M$. For $1\le q\le d$, its distance to $z_B$ is $\frac{n^2}{2}(n-q-1)/(n-q)$, bounded by $M-\Delta$ with equality at $q=1$. If neither subset is full, put $u=n-p,\ v=n-q$, both at least 2. Counting the overlap in the ambient $d$ rays gives $p+q-2m\le u+v-2$. Then $uv\ge2(u+v-2)$ gives a distance squared at most $n^2/4\le M-\Delta$. Thus all other point pairs in the listed finite set have a strict discrete gap. These formulas also give $\|z_A\|\le\sqrt M$.

## 2. Transfer the gap to the curved cell

In the scaled cell the axial candidate $bV$ has $b+CMb^2=1$, hence $b\ge1-CM$ and squared length at least $M-2CM^2$ (here $CM<1$). If $x,y$ is a scaled maximizing pair, write each as a convex mixture of the listed points. Under independent sampling from the mixtures, let $P_*$ be the probability of sampling the unordered pair $\{0,V\}$. Convexity of squared distance and the discrete gap show
\[
  M-2CM^2\le\|x-y\|^2\le M-(1-P_*)\Delta.
\]
Thus $P_*\ge1-\epsilon$ for $\epsilon=2CM^2/\Delta\le1/(16\sqrt M)$. If the first mixture has weights $a_0,a_V$ on zero and $V$, then $P_*\le\max(a_0,a_V)$. If $a_0\ge1-\epsilon$, the other mixture has weight at $V$ at least $1-2\epsilon$ because $P_*\le b_V+\epsilon$. If $a_V\ge1-\epsilon$, the other mixture instead has weight at zero at least $1-2\epsilon$ because $P_*\le b_0+\epsilon$; exchange the endpoints. In either orientation the small endpoint has norm at most $2\epsilon\sqrt M$ and the large endpoint satisfies $\|y-V\|\le2\epsilon\sqrt M$, since all listed points are within $\sqrt M$ of $V$.

Now $\langle V,g_j\rangle=1/2$, and $\|g_j\|<1$. Hence $\langle y,g_j\rangle\ge1/2-2\epsilon\sqrt M\ge3/8$ for every ray. For nonzero $x$ in the cone, $x\cdot y\ge(3/8)\|x\|$, whereas $\|x\|\le1/8$. Thus $\|x-y\|^2<\|y\|^2$: replacing the small endpoint by zero strictly improves any such pair. A maximizing pair must therefore start at zero.

Finally, $P$ has unique largest-norm point $V$: its listed vertices have strictly smaller norms except at $V$. On a unit direction the largest allowed radius in the **unscaled** cell solves $R^2+L(\hat x)R=C$, and is largest where $L(\hat x)$ is smallest, precisely at $\hat x=V/\|V\|$. Here $L(\hat x)=1/\sqrt M$. This gives the formula and uniqueness.
