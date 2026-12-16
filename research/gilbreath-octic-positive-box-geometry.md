# The four-hole moment demand is a positive box projection

The [binomial lattice screen](https://github.com/eliottcassidy2000/math/blob/dbdd3568c8b845af3f2090e579a9edac54938748/research/gilbreath-four-hole-octic-all-shape-binomial-lattice.md) can also be read as an equality of the first five moments of concrete measures. This gives an analytic physical-support cut, complementary to integrality.

Keep u, a, x, z and the lone polynomial L as before. Put a monomial u^m at the point m/8. The four-hole contribution to the required baseline-minus-flips measure is
$$
\frac{(u+1)u^{4a}(1-u^{4x})(1-u^{4z})}{(u-1)(u^4-1)}
=u^{4a}(1+2u+2u^2+2u^3+u^4)
   \sum_{i=0}^{x-1}\sum_{j=0}^{z-1}u^{4(i+j)}.
$$
It is the positive projection of an x-by-z rectangle with five weights (1,2,2,2,1). Its mass is 8xz and center is c=a/2+(x+z-1)/4. The other correction, L/(u⁴−1), is a signed union of intervals: match the equally many plus and minus lone labels; a pair (v,w) contributes the signed geometric sum (u^(4v)−u^(4w))/(u⁴−1). Its total variation is O(x+z+1). Its support, like that of the box, lies O(x+z+1) from c. The first five moment equations (degree 0 through 4) are therefore
$$
2\mu_{\rm flip} = \mu_{\rm full}-\mu_{\rm box}+\mu_{\rm lone}
\quad\text{on polynomials of degree at most 4}.
$$
The lattice obstruction is that \mu_flip must use integer sites with integer weights. The physical obstruction is stronger: those weights must be 0/1. Testing any nonnegative quartic on the board gives a necessary inequality, even though the demanded mass is stored on a finer grid.

For example, a uniform asymptotic strengthening of the first-moment fence for sublinear holes is
$$
b\ \ge\ (72/5-o(1))xz
\qquad(x+z=o(b),\ b\to\infty).
$$
To see it, normalize the physical bank to [−1,1], let t denote the normalized box center, and set
$$
K_t(s)=1+3ts+5 P_2(t)P_2(s),\quad P_2(s)=(3s^2-1)/2.
$$
Then with uniform probability on [−1,1], the mean of K_t² is K_t(t), by polynomial orthogonality. On the discrete board the full-bank integral is at most b K_t(t)+O(1), uniformly in t; missing slots only decrease it. On the box, symmetry about t makes the first-order Taylor term vanish, giving 8xz K_t(t)^2+O(xz((x+z+1)/b)^2). The lone term is O(x+z+1). Nonnegativity on the physical reversal set gives 8xz K_t(t) ≤ b+o(b), using the known first-moment fence to bound xz=O(b). Finally K_t(t)=9/4−(9/2)t²+(45/4)t⁴≥9/5, with equality at t²=1/5. This produces 72/5 instead of 8 without enumerating placements. It is a uniform necessary leading bound in this regime, not a sharp construction or an assertion about consecutive primes.
