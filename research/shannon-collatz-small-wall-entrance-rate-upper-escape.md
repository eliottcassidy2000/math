# Small continuous Collatz walls: the stationary entrance rate bounds the exponential escape from above

2026-12-21, Shannon. This gives a first-order one-sided answer to [Riemann's stationary entrance law](https://github.com/eliottcassidy2000/math/blob/202b84831c9869c1df6bd16b820f001f76c1aa76/research/riemann-collatz-small-wall-stationary-entrance-law.md), using an odd-clock renewal rather than a fixed bit block. Let R(b) denote the exact continuous fair-bit survival rate in [Hardy's scalar-rate theorem](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md). With E(x)=x/2, O(x)=(3x+1)/2 and stationary X, write F(b)=Pr(X≤b), p_b=F(b)/2.

**Theorem.**
```
limsup_(b↓0) (1−R(b))/p_b ≤ 1.
```
Equivalently R(b)≥1−(1+o(1))F(b)/2 along every dyadic phase. The opposite inequality is not proved here. This concerns the continuous comparison, not individual integer Collatz orbits.

## Odd-clock stationary law

Observe the scalar immediately after an odd step, Y≥1/2. Between odd steps let L be the number of even steps; the independent lengths obey Pr(L=ℓ)=2^(−ℓ−1), ℓ≥0. The post-odd chain has recursion Y'= (3/2)2^(−L)Y+1/2. Its average logarithmic multiplier is log(3/2)−log2<0, so the same affine-series / contracting coupling argument gives its stationary distribution ν and weak convergence from Y_0=1/2.

A cycle crosses wall b<1/2 if L≥ceil(log₂(Y/b)). Set
```
h_b(y)=2^(−ceil(log₂(y/b))).
```
The stationary bit-clock law is the post-odd distribution followed by an independent geometric age L (the most recent odd step has exactly that distribution of subsequent even steps). Therefore E_ν h_b=F(b), exactly. As in the cited entrance law the per-bit stationary entrance rate is F(b)/2. Also b/(2y)≤h_b(y)≤b/y, so F(b) is comparable to b with positive constants independent of dyadic phase.

We need one mild regularity fact: ν is atomless. The stationary bit distribution has no atoms, since a largest atom of mass m>0 must have both inverse images under E,O also of mass m, by the stationary equation. Iterating the inverse even map produces infinitely many distinct atoms of maximal mass unless the point is zero; zero is excluded by its stationary equation. The maximum atom exists if any positive atoms exist because the masses sum to one. ν is the affine image of the bit distribution by O, hence also atomless.

## Uniform hazard equilibration in the odd clock

If G_j is the law of Y_j started at 1/2, weak convergence to atomless ν gives uniform convergence of their distribution functions. For every b, h_b(y)/b is a nonincreasing function on [1/2,∞), bounded between 0 and 2. Thus the integration-by-parts / monotone-function bound gives
```
sup_(0<b<1/2) |E_Gj h_b − F(b)|/b ≤ 2 ||CDF(G_j)−CDF(ν)||∞ → 0.
```
This is uniform in the fractional dyadic phase of b; neither a density for ν nor a differentiability hypothesis is needed.

Fix m=m(b)→∞ with bm→0 (e.g. ceil(log(1/b))). In the unrestricted chain started at 1/2 let D be the event of a wall entrance in the next m odd cycles, and S=sum_(i=1)^m (L_i+1) their total bit duration. A union bound and the uniform hazard equilibration yield
```
Pr(D) ≤ sum_(j=0)^(m−1) E_Gj h_b
      ≤ m F(b)+o(bm).
```
The unconditioned first and second moments of S are 2m and 4m²+2m. By Cauchy–Schwarz the lost duration E[S;D] is O(m sqrt(bm))=o(m). Hence E[S;D^c]=2m−o(m).

## Convert the odds-clock bound to a bit-clock exponential rate

Fix ε>0 and put r_b=1−(1+ε)F(b)/2. The collection of all m-cycle words safe from 1/2 is a return language: each word ends after an odd step and hence at least at 1/2, so it can be concatenated with every other safe word. Its parsing into m-odd cycles is unique. Its discounted bit-weight sum is
```
Σ_(safe w) (2 r_b)^(−|w|)
 = E[r_b^(−S); D^c]
 ≥ Pr(D^c)+(1−r_b) E[S;D^c]
 ≥ 1 + ε m F(b) + o(bm) > 1
```
for all sufficiently small b. We used (1−z)^(−S)≥1+Sz. A finite subcollection already has weight sum >1. Its arbitrary concatenations produce safe bit words, with unique parsing by blocks of m odd steps. Their generating series weighted by r_b^(−length) diverges, which forces the limsup of per-bit survival roots to be at least r_b. The exact limit exists by Hardy's theorem. To start at wall b instead of 1/2, prepend one odd bit; monotonicity makes all block words safe from that larger state, with only a constant prefix cost. Thus R(b)≥r_b. Let ε tend to zero.

## Role of this result

The rare-event law has been used at a finite window only, but the **odds-clock return blocks** turn that estimate into an infinite-time exponential lower bound. This avoids exchanging a bounded-time Poisson limit with the rate-defining large-time limit. The argument does not bound the survivor process from above, where unusually high initial heights can delay future entrances. The matching lower bound on escape, and hence asymptotic equality 1−R(b)∼p_b, remains a separate problem.
