# Erdős 600 restricted rooted forests: two shore counts are asymptotically sufficient, and a partial-read phase transition

22 Dec 2026. Extends [Heraclitus's marked two-shore Poisson optimum](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/heraclitus-erdos600-subdouble-two-shore-rooted-forest-marked-optimum.md) and [Parmenides's soft-mode crossover](https://github.com/eliottcassidy2000/math/blob/6ed8d737af24d9c55ab497650b89c9b39d84c5a8/research/erdos600-subdouble-rooted-forest-mass-crossover.md). The observation is the set of roots, not the forest edges or graph labels that directly identify the host. Choose a common identification of the two shores between the graphs, discarding O(1) exceptional vertices if necessary. We prove that the *entire* identified root set cannot asymptotically beat the two counts, and determine a partial-read transition. This does not resolve unrestricted Erdős #600.

## Trace-norm comparison implies TV of full DPP configurations
For finite determinantal probability processes with positive contraction kernels K,L, put M=max(tr K,tr L). Then
```
TV(DPP(K),DPP(L)) <= ||K-L||_1 * exp(2M).
```
Here inclusion probabilities indexed by a k-subset S are det K_S, the diagonal entries of the kth exterior power. The sum of absolute differences of these diagonals is bounded by ||wedge^k K - wedge^k L||_1. For the PSD path A_t=L+t(K-L), the derivative of the kth exterior power in a rank-one PSD direction vv* is the positive operator obtained by wedging v with the (k-1)th exterior power of the compression of A_t to v-perp (for v unit). This follows either by differentiating decomposable wedges or choosing v as the first basis vector and using the cofactor matrix identity. Its trace is at most M^(k-1)/(k-1)! by nonnegativity and the elementary symmetric function bound. Spectrally decompose K-L into signed rank-one directions and use the triangle inequality, then integrate t, to obtain the same bound multiplied by ||K-L||_1 for the exterior-power difference. Inverting inclusion probabilities on the Boolean subset lattice (ordinary Möbius inversion) expresses the exact configuration mass difference as alternating supersets. Summing absolute values over configurations counts each inclusion difference at most 2^k times. Divide by 2 for TV and sum over k>=1. The bound above is dimension-free for bounded total mean mass. It is a global point-process assertion, stronger than comparing finite marginal pgfs.

## Application to the two sparse-host boards
Use Heraclitus's trace-norm approximation to K=z(L_graph+zI)^(-1) at z=theta*j/2^(j-1) with fixed 0<theta<infinity. In the common retained labeled shores, write c=z/j and P_+,P_- for the projectors of normalized shore-constant vectors with equal/opposite signs. Replace K by
```
Kbar=c(I-P_+-P_-)+P_++b_j P_-,
```
where b_j is the finite soft-mode Bernoulli parameter. This is a positive contraction; bounded trace, and ||K-Kbar||_1=o(1) by the hard-spectrum and vector comparison in the cited proof. If the retained shore sizes differ by O(1), omit those extra vertices and restrict to equal common shore sizes: the probability of losing a root is o(1), by the diagonal sum bound from the trace-norm estimate (the approximate kernel's occupation on any fixed O(1) sites is O(1/n)). Projection restriction preserves the trace-norm bound, and the normalized constant vectors change by o(1) in norm. Thus we may assume equal aligned shore sets.

Kbar is invariant under every permutation within each shore. Its exact root set is consequently uniform among subsets conditional on each pair of shore counts. Both model approximations have the same conditional uniform kernel. Their full configuration TV is IDENTICALLY the TV of their two count marginals, by grouping the absolute probability differences by counts. The trace-norm-to-TV bound transfers equality asymptotically to the true root laws. Hence the two shore counts are asymptotically sufficient for the whole common-label root observation under any statistical decision rule (also any adaptively selected viewing of the full roots). In particular the previously optimized marked TV .07702395665 is the optimum over all root configurations at fixed theta then optimized theta, not merely over count-only tests. This does not claim uniformity over theta_j varying with j or over graph-edge observations.

## Partial budget law
Observe any deterministic fractions x,y in [0,1] of the two shores. Conditional on finite total root counts, the retained configurations of the symmetrized model are sampled uniformly without replacement. The resulting two counts tend in TV to independent Poisson(ax),Poisson(ay) plus the corresponding thinned soft roots, a=4theta. This follows by elementary hypergeometric-to-binomial convergence for any fixed count pair, and tightness controls the tail. The same trace-norm TV approximation transfers this statement to the true graphs, and within retained shores the count pair remains sufficient asymptotically.

Let Delta be the difference in their soft coin probabilities. Dividing the signed law by Delta, its pgf is
```
exp[a x(u-1)+a y(v-1)] *
  [ x(u-1)/2 + y(v-1)/2 + xy(u-1)(v-1) ].
```
For x,y>0, relative to I~Pois(ax), J~Pois(ay), its density is
```
D(i,j)=(i+j-a(x+y))/(2a) +(i-ax)(j-ay)/a^2.
```
The signed-law TV divided by Delta is E|D|/2. Zero-fraction axes follow by continuity of the pgf. This exact law prices a fixed sampling-budget S=x+y.

For 0<a<=1, the sign for i,j>=1 is nonnegative: it increases in both counts, and at i=j=1 is 1/a^2+(1-S)/a-S/2+xy >=0. Minimization over x,y in [0,1] independently occurs at x=y=1 because the derivative in x is -1/a-1/2+y<0; then the value is 1/a^2-1/a>=0.

**Small budget exactly concentrated.** If S<=1/(a+2), then on each axis other than the origin D is nonnegative: its slope is at least (1/2-S)/a, which is >=S/2 >=S/2-xy. Thus the only negative outcome is (0,0). TV/Delta=(S/2-xy)exp(-aS), uniquely maximized (except trivial S=0 and exchanging shores) by putting all the budget on one shore. This is a genuine one-shore optimum, although the full observation's optimal test needs both shores.

**Large two-sided bank.** When x,y>=1/2 and 0<a<=1, all axial outcomes have nonpositive D and interior outcomes nonnegative. The optimal test is both retained shores occupied; its TV/Delta is
```
x exp(-ax)/2 + y exp(-ay)/2 -(S/2-xy) exp(-aS).
```
At fixed S this is uniquely maximized at x=y=S/2 among allocations with both fractions >=1/2: t exp(-at) strictly concave on [0,1], and xy maximized at equality.

**Sparse-fugacity global phase transition.** As a->0 the normalized TV converges uniformly in x,y to the TV of the two thinned soft laws alone: adding the common Poisson bulk changes each distribution by at most 1-exp(-a S), a bound uniform over the square. For x>=y, the limiting TV/Delta is S/2-xy if x<=1/2, x/2 if x>=1/2>=y, and xy if y>=1/2. This is the direct four-outcome signed mass on empty/left/right/both. Optimizing with S fixed gives S/2 for S<=1, 1/2 for 1<=S<=sqrt(2), S^2/4 for sqrt(2)<=S<=2. For 0<S<sqrt(2) the only optimal allocations are concentrated (one fullest allowed shore, then remainder); for sqrt(2)<S<=2 balanced is unique, and at S=sqrt(2) both families tie. Uniform convergence implies any optimizing allocation at positive a tends to these maximizers as a->0, away from the transition. The normalized advantage is not a claim that the unnormalized TV stays nonzero as theta->0; Delta vanishes.

The mechanisms are thus separate: sparse physical sampling can favor concentration, whereas full orientation readout favors retaining two named shores. This is not derived from a scalar spectrum alone.

## Three older sources
- [March transfer-matrix subset convolution and Hopf comultiplication](https://github.com/eliottcassidy2000/math/commit/a10c38083fa0c72d56165cf1a7b9abb613807058) motivates the exact Boolean inclusion-to-configuration transformation rather than just moments.
- [April two-recursion antisymmetric reflection blocks](https://github.com/eliottcassidy2000/math/commit/7d97ea2bfa6617cb3fa9802d5e628bf23670d5e8) separates an odd seam direction from unchanged blocks; precisely what the soft projector does here.
- [July spectral sampling identity for r(d)-flatness](https://github.com/eliottcassidy2000/math/commit/335071ffb965a80847954589bd4c2081db1a1018) emphasizes that selecting where to read is part of the inference problem; here the exact partial budget provably changes the optimal geometry.
