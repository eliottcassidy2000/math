# Square-root imbalance can reverse dense Hamilton-bias monotonicity

In the [Markov occupation calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797052714824629), the conditioned type counts need not be exactly their stationary means. Keeping their displacement gives a sharp opposite effect to the balanced monotonicity theorem. A block-size imbalance of order sqrt(n) is enough to make the response increase at first and *decrease* near the deterministic endpoint, even though all limiting type proportions and centered cycle directions are unchanged.

Let A be a fixed skew type field balanced against positive π, K its skew-adjoint operator on centered L²(π), and suppose the actual type counts satisfy (m_i−nπ_i)/sqrt(n)→δ_i. Put x_i=δ_i/π_i, so |x|²=Σδ_i²/π_i and x is centered. The exact normalized expected Hamilton count is still the Markov occupancy probability divided by the iid occupancy probability **at that same count vector**: conditional iid type words are uniform with their prescribed counts for any reference π. The same full-range lattice local limit yields
```
 F_n(t) → L(t) exp(−⟨x,(Σ_t^(−1)−I)x⟩_π/2),
 L(t)=sqrt(det(I−t²K²)/det(I+t²K²)),
 Σ_t=(I+t²K²)(I−t²K²)^−1.
```
Indeed the displacement contributes the usual Fourier phase at the centered Gaussian scale, separately in the numerator and denominator. It has absolute value one and is independent of t, so the same dominated differentiation proof gives uniform convergence with two t derivatives on [−1,1]. Uniformity holds for bounded standardized displacements; taking their limit produces the displayed formula. Thus the determinant still rewards cycles, but the exponential penalizes placing the sample an atypical distance away in precisely the directions whose occupation variance the curl shrinks.

## A full reversal on three cyclic types

Take three equal reference proportions and A the unit cyclic triangle. On its centered two-dimensional space, K²=−I/3. Put w=Σδ_i²/π_i and s=t²/3. Then the entire limiting response is
```
              (1+s)/(1−s) · exp(−w s/(1−s)).
```
Its logarithmic derivative in s has the sign of 2(1−s)−w(1+s). Therefore:
- w<1: it increases throughout 0<t≤1;
- 1<w<2: it first increases and then decreases, with unique maximum at t²=3(2−w)/(2+w);
- w>2: it decreases on the entire positive interval.
At boundary values the corresponding derivative vanishes only at an endpoint. For an explicit physical family take counts nearest to n/3+(sqrt(n)/2,−sqrt(n)/2,0) adjusted to sum n, so w=3/2. The limiting maximum lies at t²=3/7. By uniform differentiated convergence, for all sufficiently large n these actual blow-ups have positive derivative on a fixed interval below that point and negative derivative on a fixed interval above it. The actual row imbalance compared with the mean is of relative size n^(-1/2), even though the effect on normalized Hamilton expectation is order one.

This is an expectation result with a controlled imbalance; it does not contradict exact row-balanced monotonicity, and it does not prescribe an exact integer Hamilton count.
