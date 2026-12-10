# The four-output Frobenius collapse needs density-one active input

Let $G=1+X+Y-XY$, let $k\ge2$ be fixed, and let $p>k$ be an odd prime. Euler's four-corner reduction identifies the minimum number of active input sites needed for a four-output multiple of $G^k$ as the support size of $G^{p-k}$ over $\mathbb F_p$. The lower bound can be sharpened from three quarters to **density one**:
\[
 |\operatorname{supp} G^{p-k}|=(p-k+1)^2-O(p^{5/3}).
\]
In particular the asymptotically least active-site count is $(1+o(1))p^2$. The larger Frobenius quotients cannot improve it, because the first factor $G^{p-k}$ has both coordinate degrees below $p$, so its exponents do not collide when multiplied with a factor in $X^p,Y^p$.

## Count short zero gaps instead of zeros

Put $n=p-k$. Up to a nonzero binomial factor, row $i$ of $G^n$ has coefficient sequence
\[
 c_j=[X^j](1+X)^{n-i}(1-X)^i,\qquad 0\le j\le n.
\]
Writing $\delta=n-2i$, logarithmic differentiation gives
\[
 (j+1)c_{j+1}=\delta c_j-(n-j+1)c_{j-1}.
\]
There are no adjacent zero coefficients: the recurrence would propagate a pair of zeros back to the constant coefficient. All integers divided out below are less than $p$.

Suppose $c_j=0$ and $c_{j+g}=0$, with $g\ge2$. Since $c_{j+1}\ne0$, rescale the intervening coefficients by
\[
 D_t=(j+2)(j+3)\cdots(j+t+1)\,c_{j+t+1}/c_{j+1}.
\]
Then $D_0=1,D_1=\delta$ and
\[
 D_{t+1}=\delta D_t-(n-j-t)(j+t+1)D_{t-1}.
\]
Thus for fixed $j,g$ the second zero forces a root of the **monic degree $g-1$ polynomial** $D_{g-1}$ in $\delta$. As the row $i$ varies, all $\delta=n-2i$ are distinct modulo $p$. So at most $g-1$ rows can have that particular zero pair.

For a cutoff $L$, the number of zero pairs at gap at most $L$ in the entire coefficient array is $O(pL^2)$: sum that row bound over starting positions and gaps. In any row, zeros with no preceding zero within $L$ are more than $L$ apart, giving a total of $O(p^2/L+p)$ such zeros. Every other zero belongs to a counted short pair. Set $L=\lfloor p^{1/3}\rfloor$ to get $O(p^{5/3})$ zeros.

The key is comparing different rows at fixed gap, rather than lower-bounding the support of each row in isolation. Even allowing arbitrarily distant input sites does not replace the nearly full $p$-by-$p$ patch required for the four-output prime collapse.

Related: [the exact aperture threshold](slack_seminar_rectangle_eight_distance_invisible_all_finite_characteristics_20261210.md) and [the four-corner factorization criterion](slack_seminar_box_corner_multiple_exact_factorization_all_dimensions_20261210.md).
