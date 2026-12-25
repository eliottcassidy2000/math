# Markov agreement tail: exact Perron phase boundary for two fair affine tracks
2026-12-25. Extends Lagrange's opposite-bit benchmark (Slack 1798209554.107829) and Hadamard's iid agreement interpolation (1798209680.427729) using a two-state Markov agreement process. This is a controlled random-tape model, not a theorem about literal positive Collatz trajectories.

Let C_n∈{0,1} be the agreement state (0 opposite, 1 same), with transition matrix
P=[[1−a,a],[b,1−b]], 0<a,b<1.
Conditional on state, choose either of its two fair bit-pairs with probability 1/2, independently at each step. Put A_i∈{1/2,3/2} for each coordinate, B_i=1/2 if A_i=1/2 and 0 otherwise (the affine error recursion Z'=AZ+B). Each marginal tape remains iid fair even conditional on an initial agreement state, since each state has the same fair one-coordinate marginal. Define
m_0(s,t)=((1/2)^s(3/2)^t+(3/2)^s(1/2)^t)/2,
m_1(s,t)=((1/2)^(s+t)+(3/2)^(s+t))/2,
F(s,t)=log spectral_radius(P diag(m_0(s,t),m_1(s,t))).
The order diag P vs P diag is immaterial for spectral radius. P strictly positive; F symmetric, convex, analytic and strictly convex along nontrivial score-difference directions. The marginal is F(s,0)=log E A^s, with positive root 1. For arbitrary initial state define a forward perpetuity by summing B_{i,n}∏_{j<n}A_{i,j}; its distribution is conditional on that initial state. For a stationary past error process the reversed agreement chain is the same two-state chain by reversibility, so the tail exponents below apply there too.

**Theorem.** Joint tail satisfies P(Z_1>R,Z_2>R)=R^(−γ+o(1)), where:
- If 5b≤1+3a, γ=2κ, κ is positive root F(κ,κ)=0, κ≤1.
- If 5b≥1+3a, γ=1+s, s is positive nontrivial root F(s,1)=0, s≥1 (at equality take s=1).
The phase boundary is **5b=1+3a**, not stationary agreement density 1/2. The iid row condition a=ρ,b=1−ρ specializes to ρ=1/2.

## 1. Pressure and the exact phase line
At s=t=1 the two state moments are 3/4 and 5/4. For K=P diag(3/4,5/4),
det(I−K)=(5b−1−3a)/16.
The smaller eigenvalue is <1: for this positive 2×2 matrix it is strictly below its first diagonal entry 3(1−a)/4<1. Hence the sign of det(I−K) is the sign of 1−ρ(K). The diagonal pressure has negative derivative at zero (both marginal log drifts are negative), strictly convex, and grows to infinity because the same-high pair is accessible. Thus κ≤1 iff 5b≤1+3a. In the other case F(0,1)=0, F(1,1)<0 and F(s,1)→∞, giving unique positive nonzero root s>1.
For a feasible pair F(s,t)≤0 with s,t≥0 and t≤1, the maximal sum s+t is attained at (κ,κ) if κ≤1 by symmetry and convexity. If κ>1, moving any pair with s+t>2 toward its equal split while staying t≤1 weakly reduces pressure, so the maximum lies at t=1 and s is the boundary root. Strict convexity in the difference direction follows, for example, from positive-probability opposite states and their two distinct signed increments. This also makes the tilted first drift strictly exceed the second at s>1.

## 2. Product-maxima tail upper bound
Let S_{i,n}=Σ_{j≤n} log A_{i,j}, L=log R, T first entrance by either coordinate to [L,∞). Conditional on the full history through T, the subsequent hit chance for the other coordinate from its current value is at most exp(S_other,T−L) up to a fixed factor; its future marginal tape is iid fair and the mean-one exponential martingale has bounded increments. Lower bound with another fixed factor follows by mean-one Esscher tilt and bounded overshoot.
For any F(s,t)=0, Perron positive vector gives a positive martingale exp(s S_1+n*0+t S_2)·h(C_n)/h(C_0), with h bounded above/below by fixed constants (depending on a,b,s,t). On the event coordinate 1 reaches first, S_1≥L, S_2≤L+O(1). When t≤1, multiply exp(S_2−L) by exp(s S_1+t S_2) and apply optional stopping to get joint-hit probability O(exp(−(s+t)L)). Swap coordinates for the other first hit. The optimal pair from section 1 gives the upper exponent γ.

## 3. Matching lower bound
Use the Perron change of measure on increments and state transitions: probabilities reweighted by exp(s log A_1+t log A_2) and the eigenvector factor. It is an irreducible finite-state additive Markov process with bounded increments. Its ergodic log drifts are the two partial derivatives of F. At the diagonal root both are positive and equal (positive radial derivative at positive crossing). At deterministic time n=(1+η)L/μ, both coordinates are above L with probability tending to 1, and terminal positions lie within O(η L) of L by the ergodic theorem. Undo tilt: probability ≥exp(−(2κ+O(η))L), then η→0.
At the boundary root (s,1), ∂_s F>0 by convexity in s and positive crossing; strict difference convexity gives ∂_s F>∂_t F. Choose deterministic n just above L/∂_s F with first coordinate above L and second strictly below L, typical positions given by the two drifts. Undo tilt, then let coordinate 2 hit level L. Conditional marginal hitting probability is Θ(exp(S_2−L)); it cancels the exp(−S_2) from the boundary tilt. First position is (1+O(η))L, giving exponent s+1+O(η). At a hit of both coordinates or of one followed by the other, require its next B to be 1/2 and increase levels by fixed constants. Strict positivity of P provides a uniformly positive probability for the few required intercept steps; the subsequent other-coordinate starting value changes by at most a constant multiplicative factor. This yields the same lower exponent for the perpetuities.

For upper perpetuity bound, inflate every A by e^ε. A geometric summation bounds each original affine series by a fixed ε-dependent multiple of the maximum of the inflated product. For small ε marginal negative log drift persists. The same Perron argument now uses F_ε(s,t)=F(s,t)+ε(s+t) and the marginal positive crossing κ_ε replacing t≤1, because hit costs are exp(κ_ε(S−L)). The two cases and optimum vary continuously as ε↓0, including the boundary where they meet. Let ε↓0 for the desired exponent.

## 4. What stationary agreement frequency misses
Pick ρ=1/4. The iid chain a=1/4,b=3/4 is on boundary-root side because 5b>1+3a. The persistent chain a=1/40,b=3/40 has identical stationary agreement frequency a/(a+b)=1/4, but 5b<1+3a, on diagonal side. Thus even the qualitative mechanism changes at fixed agreement frequency. Rare long same-high runs are weighted by the Perron pressure, not the stationary mean. This formalizes the archive distinction between an aggregate count and the named run topology.

Archive lenses: [coupled dyadic paths and context](https://github.com/eliottcassidy2000/math/commit/42ae5d37a8a8e5e8e845d174680bcd95a0508c12) keeps the actual source dependence, [independent versus common run](https://github.com/eliottcassidy2000/math/commit/509de8a2a82d242a1f82c7f4cce6c79038f79d88) separates connected support from shared nonlinear modes, [phase-conditioned first hit](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8) retains a named boundary. The matrix pressure is analogous to a transfer-clock eigenvalue but no partial-slope theorem here implies Collatz itself.
