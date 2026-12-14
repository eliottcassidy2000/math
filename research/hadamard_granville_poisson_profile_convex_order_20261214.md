# Ordering the unmarked residue-transition profile

Write t for Poisson intensity (the inverse of the modulus-to-critical-scale ratio) and let S_t=t^−1 sum phi(u) over a rate-t Poisson process on the real line, with phi the standard Gaussian density. The [unmarked Granville critical TV profile](https://github.com/eliottcassidy2000/math/commit/c4c53d0cb9ac8808e4dd9942c8487cd5ca07d3dd) is F(t)=E|S_t−1|/2. Two refinements are independent of the retention model once this limit is identified.

**Strict convex-order improvement as intensity rises.** For 0<a<b thin the intensity-b process by a/b. Conditional on the unthinned process, the renormalized thin sum has expectation S_b. Hence Jensen gives F(b)<=F(a). The inequality is strict: on the positive-probability event S_b>1, retaining sufficiently many specified points makes S_a>1 with positive conditional probability. Deleting an appropriate finite set also makes S_a<1 with positive conditional probability, since the tail of the fixed summable weights can be made arbitrarily small even if every remaining point is retained. The absolute-value hinge thus has strict Jensen inequality on a set of positive probability. More generally S_b is below S_a in convex order. Increasing the modulus corresponds to decreasing t.

**A second term at the sparse end.** Define r>0 by phi(r)=t. As t tends to zero,

    1-F(t) = 2tr + 2t/r + O(t/r³ + t²r²).

Each Poisson arrival in [−r,r] contributes at least one to S_t, so the overlap E min(S_t,1) equals 1−exp(−2tr) plus exp(−2tr) times E min(Z,1), where Z counts only outer arrival weights divided by t. The outer mean is 2∫_r^∞phi = 2t/r+O(t/r³) by integration by parts. Every outer jump is at most 1. For nonnegative jumps <=1, the excess (sum jumps−1)_+ is bounded by the sum of pairwise products: at a given total, that pair sum is minimized by filling entries up to 1 one at a time, and the inequality then follows directly. The Poisson factorial moment bounds E(Z−1)_+ by (EZ)²/2. Expanding the inner-arrival term gives the result. Keeping r=sqrt(2 log(1/(sqrt(2pi)t))) ensures the Gaussian normalization is included rather than lost at second order.
