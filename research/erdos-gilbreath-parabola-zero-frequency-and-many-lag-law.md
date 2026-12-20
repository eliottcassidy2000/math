# The zero-carry rate is random, and three distant reads retain a slope relation

Let \((x,y,c)\) be Haar on the three-torus, let \(X_i=\{x+iy+\binom i2 c\}\), and put \(I_i=\mathbf1_{X_i-3X_{i+1}+3X_{i+2}-X_{i+3}=0}\). [The curvature calculation](https://github.com/eliottcassidy2000/math/blob/549f0f65451ec4d886b21e4a8653c2fb0dc3b6ed/research/gilbreath-parabola-zero-carry-long-lag-curvature.md) gives \(p(c)=E[I_0\mid c]\), a piecewise quadratic, and the positive long-lag covariance. The empirical rate converges almost surely to this **random** \(p(c)\), whose exact distribution is
\[
 \Pr(p(c)\le z)=
 \begin{cases}
 0&z<1/4,\\
 2\sqrt{z-1/4}&1/4\le z\le5/18,\\
 1-2\sqrt{2(1/3-z)}&5/18\le z\le1/3,\\
 1&z>1/3 .
 \end{cases}
\]
Thus individual long chart runs do not estimate a universal failure rate \(8/27\). Moreover the long-lag covariance approaches its limiting value \(13/14580\) within \(O(\log h/h)\), and the mean-square error of the empirical rate about \(p(c)\) is \(O(\log^2 N/N)\).

For the almost-sure statement, conditional on an irrational \(c\), the orbit \((x_i,y_i)=(x+iy+\binom i2c,y+ic)\) is equidistributed on the two-torus: every nontrivial character gives a polynomial with irrational leading coefficient, so [Weyl's criterion and theorem](https://gdz.sub.uni-goettingen.de/id/PPN235181684_0077) apply. The zero event has polygonal boundary of area zero; averaging its indicator gives \(p(c)\). Inverting the two pieces of the formula for \(p(c)\) on \([0,1/2]\) gives the displayed CDF.

## Any fixed arithmetic pattern of distant reads

Fix distinct nonnegative integers \(a_1,\ldots,a_r\) and sample at times \(a_jh\). In the limit one can generate the local phase at time \(a_j h\) by
\[
 (x_j,y_j,c)=
 \bigl(x+a_jU+a_j^2 W+\tbinom{a_j}2 V,\ y+a_j V,\ c\bigr)
 \pmod1 ,
\]
with \(x,y,c,U,V,W\) six independent Haar coordinates. The error in probabilities of any prescribed vector of zero and nonzero marks is \(O_{a_1,\ldots,a_r}(\log h/h)\).

To verify this, note the same algebraic formula holds at finite \(h\) with \(U=hy\), \(V=hc\), \(W=\binom h2c\); use \(\binom{a_jh}2=a_j^2\binom h2+a_j(a_j-1)h/2\). Approximate the polygonal test and its complement by product Fejér convolutions of frequency cutoff \(K\). These are bounded between zero and one and have \(L^1\) error \(O(\log K/K)\): translation by \(s\) changes the indicator on a set of mass \(O(\|s\|)\), and the Fejér kernel has absolute first moment \(O(\log K/K)\) by its bounds \(O(K)\) and \(O(1/(K|s|^2))\). The error of a product is bounded by the sum of the marginal errors under either law, since all local phase marginals are Haar.

After expansion of the product, require characters to cancel. The original \(y\)-coordinate requires \(A+Bh=0\); the original \(c\)-coordinate requires \(C+Dh+E\binom h2=0\), with the integer coefficients \(A,B,C,D,E\) bounded by a fixed pattern-dependent constant times \(K\). Take \(K\) a sufficiently small fixed multiple of \(h\). A nonzero leading coefficient would dominate the lower degrees, so these conditions are equivalent to all five coefficients vanishing, along with the ordinary \(x\)-coefficient. Exactly those six cancellations occur in the independent Haar law above. This supplies the claimed rate.

For two reads, the two slopes \(y+a_j V\) are independent uniforms (the integer matrix has nonzero determinant), as are the two intercepts conditional on the slopes and curvature. Hence the limiting joint zero probability is \(E[p(c)^2]\), sharpening the error in the previous two-read theorem. Also \(E[I_i\mid c]=p(c)\) exactly, so the lag covariance of the centered variables \(I_i-p(c)\) is \(O(\log h/h)\). Summing those covariances over the empirical average gives \(O(\log^2 N/N)\).

For three equally spaced reads, the three intercepts are again independent uniforms, since their matrix in \(x,U,W\) is Vandermonde with nonzero determinant. The three slopes are not independent: the middle still lies in arithmetic progression with the other two on the circle. If \(g_c(y)=\Pr_x(I_0=1\mid y,c)\), the limiting triple-zero probability is therefore the integral of \(g_c(y)g_c(y+V)g_c(y+2V)\) over Haar \(c,y,V\), not an assumption of conditional independence from the curvature alone. This formula does not assert that the integral differs from \(E[p(c)^3]\); it isolates what must be checked. All these statements are for the unfiltered Haar chart and say nothing about consecutive prime gaps.
