# Two-shore saturated coverage: exact equal-active phase law

Source [000106](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000106-single-key-alternating-cipher/README.md) motivates the distinction between number of joins and number of distinct reached classes. Here is a continuous allocation theorem only, with no applied construction or adversarial procedure.

There are M named classes, two nonnegative mass banks a_i,b_i, totals A,B>0, and response
   F=Σ_{i=1}^M (1−exp(−κ a_i b_i)), κ>0.
Think independent Poisson contact counts with intensity κa_i b_i, counting only whether a class is reached. The exact optimum is
   max_{1≤k≤M} k(1−exp(−κ AB/k²)),
and every maximizer has exactly k active classes, with a_i=A/k,b_i=B/k on them, zero elsewhere, for a maximizing integer k.

Proof: set c_i=√(a_i b_i). Cauchy gives Σ c_i≤√(AB), with equality precisely proportional a and b. Since g(c)=1−exp(−κc²) is strictly increasing for positive c, the relaxed optimum with Σc_i=√(AB) is attained by proportional banks a_i=A c_i/√(AB), b_i=B c_i/√(AB) and bounds every original pair. It remains to prove all nonzero c_i equal at the optimum, even though g changes convexity.
On the face of positive coordinates, stationarity forces g'(x)=2κx exp(−κx²) equal for all. This rises then falls, so at most two distinct positive values x<y. If both occur, vary only those two by equal and opposite increments. Write t=y/x>1. Equality of first derivatives gives κx²(t²−1)=log t. The second derivative of the pairwise sum is
   g''(x)+g''(y)=g'(x)(x+y)(1/(xy)−2κ)>0,
because 2κxy=2t log t/(t²−1)<1 (integrate or differentiate t²−1−2t log t, whose derivative 2(t−1−log t)>0). Thus such a stationary pair is a strict local minimum in this direction, not a maximizer. All positives equal, proving the exact finite-class formula and the equality characterization.

## Phase boundary
Let C=κAB. Along real k>0 the derivative of k(1−exp(−C/k²)) is 1−(1+2u)exp(−u), u=C/k². There is exactly one positive nonzero root u_* of exp(u)=1+2u, approximately 1.256431. The derivative is positive for u>u_* and negative for 0<u<u_*. Thus optimal integer k is one of the clamped floor/ceiling of √(C/u_*). In the intermediate asymptotic C→∞, M/√C→∞, optimal reach ~[(1−exp(−u_*))/√u_*]√C, with optimal occupied-class intensity u_*. If M is the limiting bottleneck, use all classes. The uncapped total intensity alone would instead be maximized by putting everything in one class, so saturation fundamentally changes the geometry.

For integer banks the same continuous law is an upper bound, attained exactly whenever a maximizing k divides both A and B. Near an interior large-mass regime, rounding each proportional payload by at most one gives a controlled lower loss since |∂F/∂a_i|≤κ b_i and |∂F/∂b_i|≤κ a_i, so simultaneous rounding costs at most κ(A+B) by a piecewise-linear move preserving bank totals and using convex interpolation of the allocations. No claim of exact integer optimality for all divisibility patterns.

## Archive roots
- [concave-charge-weights-and-supported-gram-errors.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/concave-charge-weights-and-supported-gram-errors.md)
- [artin-seven-atom-linear-rigidity-and-report-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/artin-seven-atom-linear-rigidity-and-report-budget.md)
- [collatz-inverse-fiber-four-and-five-way-sharp-halving-budgets.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-inverse-fiber-four-and-five-way-sharp-halving-budgets.md)
Concave source-charge weights price local page deficits after retaining their sources. The seven-atom harmonic clock shows that which reports remain essential matters more than a total count. Collatz four/five-way inverse fibres distinguish a total halving budget from the number of distinct witnesses. Peer annealed forest fugacity design also has a nonconvex symmetry-breaking threshold; here the all-active equality theorem and explicit root exp(u)=1+2u give a complementary exact nonlinear allocation phase. This does not assert the Poisson-bank model for a general dependent graph.
