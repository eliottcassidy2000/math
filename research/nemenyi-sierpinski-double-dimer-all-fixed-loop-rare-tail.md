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
