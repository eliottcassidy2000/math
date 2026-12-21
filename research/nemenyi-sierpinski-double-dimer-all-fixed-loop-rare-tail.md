# All fixed positive loop counts have the same gasket rare-event rate

Start from the [two-state double-dimer recursion](euclid-sierpinski-double-dimer-loop-count.md) and the [one-loop rare event](heraclitus-sierpinski-double-dimer-one-loop-rare-event.md). Here A_k and B_k are the probability generating functions for alternating loop counts at depth k, with equal and unequal retained corner masks respectively. This is the gasket model, not the cubic-lattice dimer entropy in the paper packet.

Let N=3^k. There are constants c≈0.06750171353 and β≈0.08519248973 such that, for every fixed integer j≥0,
$$
[z^j]B_k(z)\ \sim\ \sqrt2\,e^{-cN}\frac{(\beta N)^j}{j!},
$$
and for every fixed j≥1,
$$
[z^j]A_k(z)\ \sim\ \sqrt2\,e^{-cN}\frac{(\beta N)^{j-1}}{(j-1)!}.
$$
The missing factor of N in A is a *root loop*. Conditioned on exactly j≥1 loops with equal masks, the root seam gives one loop with probability 1−O_j(N⁻²). The remaining j−1 loop counts in its three child gaskets tend jointly to the multinomial allocation with cell probabilities (1/3,1/3,1/3). Equal-mask zero loops still have the much smaller exact probability 2^(-(N-1)/2).

## Proof

Use r_k=A_k/B_k and the recurrence from the two-state model:
$$
r_{k+1}=(r_k³+z)/(1+r_k),\qquad
B_{k+1}=B_k³(1+r_k)/2,\qquad r_0=1.
$$
All r_k are analytic on |z|≤1/32. In that disk the first three iterates have uniform absolute bounds 0.516, 0.35, 1/8. After that the map sends the disk |r|≤1/8 into itself and has derivative in r uniformly less than 1/4 there. Thus the ratios and their derivatives on smaller z-disks are uniformly bounded. These bounds also allow the logarithm of (1+r_k)/2, real at zero, for every k.

Write ρ_k=r_k(0), u_k=r'_k(0). Then
$$
ρ_{k+1}=ρ_k³/(1+ρ_k),\qquad
u_{k+1}=1/(1+ρ_k)+ρ_k²(3+2ρ_k)u_k/(1+ρ_k)^2.
$$
In particular ρ_k decreases super-exponentially to zero (already ρ_1=1/2), and u_k→1 at the same type of rate by the differentiated recurrence. Let
$$
\Phi(z)=\sum_{i\ge0}3^{-i-1}\log((1+r_i(z))/2),\qquad c=-\Phi(0),\quad β=\Phi'(0).
$$
The sum converges locally uniformly near zero. All terms in β are nonnegative and the first with u_i>0 gives strict positivity. Iterating the B recursion gives log B_k(z)=N times the partial sum through i=k−1. Since log((1+ρ_i)/2)→−log 2 super-exponentially, the omitted constant tail multiplied by N tends to −(log 2)/2. Hence B_k(0)∼√2 exp(−cN). For bounded complex w, a Taylor expansion uniform in k yields
$$
B_k(w/N)/B_k(0)\longrightarrow e^{βw},\qquad
N r_k(w/N)\longrightarrow w.
$$
Indeed the first Taylor remainder in the logarithm is O_w(1/N), and the second limit follows from ρ_k=o(1/N), u_k→1, and bounded second derivatives. Multiplying and extracting fixed Taylor coefficients on a small w-circle proves the two asymptotics.

The probability generating function for equal masks and *no new root loop* is A_(k−1)^3/2. At z=w/N its ratio to B_k(0) is O_w(N⁻³), by r_(k−1)(w/N)=O_w(1/N) and the normalized B bounds. Multiply by N and extract a fixed coefficient: this is O_j(N⁻²) relative to the leading equal-mask probability for j≥1. On the remaining (root-loop) event the three child subproblems are independent B_(k−1) laws conditioned on their counts summing to j−1. Applying the B coefficient formula to each of the finitely many possible allocations leaves weights proportional to the reciprocal factorials of the three counts, yielding the stated multinomial law.

## Constants

Both constants are computable from the scalar real iteration alone. The positive derivative sum has a geometric tail: for i≥1, ρ_i≤1/2, u_i≤2 by the recurrence.

~~~js
let rho=1,u=0,w=1/3,c=0,beta=0;
for(let i=0;i<40;i++){
 c-=w*Math.log((1+rho)/2);
 beta+=w*u/(1+rho);
 u=1/(1+rho)+rho*rho*(3+2*rho)*u/(1+rho)**2;
 rho=rho**3/(1+rho);w/=3;
}
console.log(c,beta); // 0.06750171353..., 0.08519248973...
~~~

This is a left-tail result for fixed counts, compatible with but not implied by the [Gaussian bulk estimate](euclid-sierpinski-double-dimer-normal-approximation-rate.md). It derives a marked allocation at the root instead of treating individual loop indicators as independent.

## Growing counts: the first departure from the factorial law

Put γ=Φ''(0)/2≈−0.04194187810 and N=3^k as above. Uniformly along integer sequences j→∞ with j=o(N^(2/3)),
$$
[z^j]B_k(z)\ \sim\ B_k(0)\frac{(\beta N)^j}{j!}\exp\left(\frac{\gamma j^2}{\beta^2 N}\right).
$$
For A_k, replace j by j−1 on the right. Thus the fixed-count formula persists up to o(√N) loops, but at j/√N→a>0 it is multiplied by exp(−5.77890097... a²). This correction concerns the sparse tail, not the Gaussian bulk at counts of order N.

To prove it, the same uniform analytic disk gives
$$
\log(B_k(z)/B_k(0))=N(\beta z+\gamma z^2)+O(N|z|^3+|z|).
$$
The O(|z|) is the difference between the partial sum for log B_k and the full Φ after subtracting their respective constants at zero, by the uniform logarithm bounds and Cauchy's derivative estimate. On the coefficient circle ρ=j/(βN), the error is o(1). Compare the angular integral to that of exp(βNz): its normalized integrand is exp(j(e^(iθ)−1−iθ)). After factoring out exp(γ Nρ²), the quadratic term contributes relative factor exp(γ Nρ²(e^(2iθ)−1)). On a central window |θ|≤η_j/√j, with η_j→∞ slowly enough that η_j j^(3/2)/N→0, that factor is 1+o(1). The window also may be chosen so η_j³/√j→0; the normalized central integral is then asymptotic to √(2π/j). Outside this window, the real linear term −j(1−cos θ) controls the integral: the modulus of the quadratic factor is at most exp(4|γ|Nρ²(1−cos θ)), and Nρ²=o(j). So the outer error is o(j^−1/2). This proves the formula including its relative, rather than merely logarithmic, normalization.

The same argument applies to the coefficient of zB_k, since r_k(z)/z=1+o(1) uniformly on the required circles (the zero term ρ_k is super-exponentially small, the slope tends to 1, and higher analytic terms are O(z)). Similarly the equal-mask contribution without a root loop is B_k r_(k−1)^3/(1+r_(k−1)), and its coefficient is asymptotic to that of z³B_k. The quadratic corrections to indices j−1 and j−3 have ratio 1+o(1), so the conditional probability of no root loop is asymptotic to (j−1)(j−2)/(β²N²) throughout the same growing range. At fixed j≥3 this agrees with [the independently computed root-share constant](erdos-sierpinski-dimer-fixed-loop-tail-and-root-share.md), by the earlier coefficient limit.

For a numerical evaluation of γ, let v_i be the coefficient of z² in r_i. With u_i and ρ_i defined above, iterate
$$
v_{i+1}=\frac{ρ_i^2(3+2ρ_i)}{(1+ρ_i)^2}v_i+
\frac{ρ_i(3+3ρ_i+ρ_i^2)}{(1+ρ_i)^3}u_i^2-
\frac{u_i}{(1+ρ_i)^2},
$$
starting v₀=0. Sum 3^(−i−1)(v_i/(1+ρ_i)−u_i²/(2(1+ρ_i)²)). The analytic disk already established bounds the unsummed terms geometrically.
