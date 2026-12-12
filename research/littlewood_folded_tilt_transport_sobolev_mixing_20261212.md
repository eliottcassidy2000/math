# Glued tilted rectangles mix at a Diophantine rate, not through a spectral gap

The [folded-circle transport dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/f535f82a2b556cbb7ffb26c7f51aa1561156ba82) for near-optimal square-permutation repairs turns the tilt choices $t_1,\ldots,t_d$ into commuting cosine multipliers. The same transport may have completely different convergence behavior depending on how it is observed. Francis Su's [circle-walk paper](https://math.hmc.edu/su/wp-content/uploads/sites/10/2019/06/Convergence-of-random-walks.pdf) studies the related discrepancy metric for the single irrational rotation. Here the rate is in Sobolev-to-$L^2$ operator norm for the folded transport, including repeated gluing of several tilts.

Write $K_t$ for the average of the shifts by $\pm t$ on the circle of length two, acting on functions folded onto $[0,1]$, and $\Pi$ for projection onto constants. Let $K=\prod_{i=1}^d K_{t_i}^{n_i}$ with $n_i\asymp n$. Then:

1. If at least one tilt is irrational, this family converges strongly in $L^2$ to $\Pi$, but $\|K-\Pi\|_{L^2\to L^2}=1$ at every finite time. Started from a point, its law always has finite support, so there is no convergence to uniform measure in total variation.
2. For any tuple, the $H^s\to L^2$ norm is at least a constant times $n^{-ds/2}$, for $s>0$.
3. If the tuple is simultaneously badly approximable, meaning $\max_i\|jt_i\|_{\mathbb R/\mathbb Z}\ge c j^{-1/d}$ for every $j\ge1$, the lower bound is sharp: the norm is $\Theta(n^{-ds/2})$. In particular one badly approximable tilt (e.g. the golden-ratio conjugate) gives $\Theta(n^{-s/2})$. With a general uniform Diophantine bound $c j^{-\tau}$, the upper bound becomes $O(n^{-s/(2\tau)})$.

## Proof

The normalized cosine modes diagonalize the operators. In mode $j$ the eigenvalue is $\prod_i\cos(\pi j t_i)^{n_i}$, and the Sobolev-to-$L^2$ operator norm off the constants is exactly
\[
 \sup_{j\ge1}(1+j^2)^{-s/2}\prod_i|\cos(\pi j t_i)|^{n_i}.
\]
A single irrational tilt forces each fixed nonconstant mode to zero, and dominated convergence of squared coefficients gives strong convergence. Simultaneous approximations make every factor as close to one as desired at some large $j$, proving that the unsmoothed norm is nevertheless one. Finite support follows from the finite set of possible signed sums, followed by folding.

Put $\delta_i=\|jt_i\|_{\mathbb R/\mathbb Z}$. There is a uniform upper bound $|\cos(\pi jt_i)|\le \exp(-c_0\delta_i^2)$; when all $\delta_i\le1/4$, the reverse inequality holds with a larger constant in the exponent. The simultaneous Diophantine lower bound implies a mode upper bound $O(j^{-s}\exp(-c_1nj^{-2\tau}))$. Set $x=nj^{-2\tau}$ and maximize $x^{s/(2\tau)}e^{-c_1 x}$, giving the claimed rate.

Conversely, partition the unit $d$-cube into $L^d$ equal boxes and place the $L^d+1$ points given by multiples of the tilt tuple modulo one. Their pigeonhole difference gives $1\le j\le L^d$ with all $\delta_i\le 1/L$. Choose an integer $L\asymp\sqrt n$ with $L\ge4$. This mode survives with magnitude bounded below by a positive constant since $\sum_i n_i\delta_i^2=O(1)$, and its Sobolev weight is $\Omega(n^{-ds/2})$. This proves the sharp rate when the simultaneous upper bound applies.

Thus an irrational clock can lose every fixed reading and still preserve the worst unsmoothed reading arbitrarily well at every finite depth. Several tilts need not act like one: the simultaneous Diophantine dimension can increase the smoothing rate without producing a spectral gap.
