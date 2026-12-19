# Even all proper Gaussian marginals can miss the winning column

The [three-column sharp quota triangle](./absolute-shtuka-gaussian-pair-data-sharp-three-column-quota-region.md) is a pair-marginal statement. At every order n≥3 there is a smooth joint density in which **all proper marginals are independent standard Gaussians**, but the rank-one winner gradient is nonuniform. Thus increasing the order of retained Gaussian reports to n−1 does not generally suffice.

Work first with uniform scores u_1,…,u_n∈(0,1). Put G(u)=u(1−u), f(u)=1−2u, and B(u)=G(u)^(n−1). Write μ=∫₀¹ B(u)du. On the unit cube use joint density
```
1 + ε [B(u_n)−μ] ∏_(i<n) f(u_i),    −1≤ε≤1.
```
It is positive since all factors have magnitude at most one, and integrating out any coordinate annihilates the perturbation: both f and B−μ have mean zero. Every proper marginal is therefore the independent uniform law. Applying Φ⁻¹ coordinatewise gives smooth positive Gaussian-marginal densities with the same property, and monotonicity preserves the full ordering.

For the marked last column, integrate on the event u_i<u_n for all i<n. Since ∫₀^u f(v)dv=G(u), its winner probability is exactly
```
s_n=1/n + ε ( ∫₀¹ B(u)^2 du − μ^2 ).
```
The coefficient is strictly positive because B is nonconstant. The other n−1 quotas are equal by symmetry. If an explicit coefficient is needed, the beta integral gives
```
Var(B)= ((2n−2)!)²/(4n−3)! − [(n−1)!²/(2n−1)!]².
```
In the one-row all-ones matrix, the entropy budget is the entropy of this quota vector and is strictly lower than log n whenever ε≠0. In tournament terms, averaging any observable supported on a proper subset of score labels gives exactly the independent answer; the event that the last vertex wins **all** its comparisons still detects the missing top-order joint law.

This construction does not classify the full quota region at n>3 or address any Lean hypotheses beyond the proper score marginals. It supplies an exact hierarchy of obstructions to replacing a common layer law by an arbitrary fixed order of marginal reads.
