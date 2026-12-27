# First multiplicative Collatz crossing: sharp forward/reverse carry product and exact finite optimizer
2026-12-27. Deterministic statement for every parity word whose first strictly descending *multiplier* occurs at its terminal step. Does not require or prove an actual descent on every positive orbit.

Let β=log₂3, r≥1 odd marks, k=ceil(βr). The first multiplicative crossing at k is exactly: the odd marks in zero-based positions i_0<...<i_{r-1} satisfy j≤i_j≤floor(βj). Indeed just before j-th odd there are j prior odd steps, so nonnegative log multiplier requires i_j≤βj; and in the final even tail the first negative log multiplier occurs at k. All such words give literal parity cylinders by the odd-multiplier triangular lift.

Forward carry C=Σ_j 3^{r-1-j}2^{i_j}; reversed-word carry C*=Σ_j 3^j2^{k-1-i_j}. Set h_j=βj−i_j≥0, L=ln2, A=Σ exp(−Lh_j), B=Σ exp(Lh_j). Then
CC*=3^{r-1}2^{k-1} A B.
The older Cauchy inequality gives AB≥r². Here the arithmetically forced fractional phases h_j mod1={βj} improve that constant sharply.

## 1. Sharp all-word asymptotic
For any lifts h_j, define the balancing center c=(ln(B/A))/(2L). Then sqrt(AB)=Σ cosh(L(h_j−c)). For fixed fractional phase u_j={βj}, any lift lies at least the circular distance d(u_j,c mod1) from c. Hence
sqrt(AB)/r ≥ (1/r)Σ cosh(L d(u_j,c mod1)).
The irrationality of β follows from 2^a≠3^b. Equidistribution of {jβ} follows directly by evaluating the geometric sum of exp(2πi m jβ) for each nonzero integer m and approximating continuous periodic functions uniformly by trigonometric polynomials. The translates of the continuous periodic function cosh(Ld(u,0)) have a common Lipschitz bound, so convergence is uniform in c by a finite mesh; or the Fourier proof is uniform directly. Therefore
liminf inf sqrt(AB)/r ≥ ∫_{−1/2}^{1/2} cosh(Lx) dx = 2 sinh(L/2)/L=1/(sqrt(2)ln2).
Conversely the *latest* word i_j=floor(βj) is feasible and h_j=u_j. Its averages converge to ∫_0^1 exp(−Lx)dx=1/(2L), ∫_0^1 exp(Lx)dx=1/L, giving the matching product.
Thus
**min CC*/[r² 3^{r−1}2^{k−1}] → 1/[2(ln2)²]=1.0406844905028...**
No random walk heuristic is used. More quantitatively if D_r is the circular interval discrepancy of the r phases, the error in the min ratio is O(D_r) by the bounded-variation integral discrepancy inequality (integration by parts against the empirical distribution). This is a strict universal asymptotic improvement over the termwise Cauchy constant 1, achieved by a literal first-crossing word.

## 2. Exact finite optimization and every supported lower joint carry pair
For fixed c∈R, the minimization of Σ cosh(L(h_j−c)) separates over j if i_j is chosen nearest βj−c among integers in [j,floor βj]. Choose
i_j(c)=clamp(round(βj−c), j, floor βj).
These individual minimizing choices automatically form one legal word: each of round(βj−c), j, floor(βj) increases by at least one on increasing j, and min/max preserve that property. At a rounding tie either adjacent choice is valid by taking one-sided limits. Thus there is no hidden global monotonicity cost.
sqrt(AB)=min_c Σ cosh(L(h_j−c)); interchange the two minima (finite word set). This proves the above family contains an exact finite product minimizer. It also contains all supported minima of λA+μB for λ,μ>0, by choosing c=ln(λ/μ)/(2L), since this functional equals 2 sqrt(λμ) Σ cosh(L(h_j−c)). This describes the supported convex frontier, not a claim all discrete Pareto-efficient points are supported.

An exact algorithm starts c=0 with latest word and sweeps all breakpoints c=βj−a+1/2, j<a≤floor βj. At a breakpoint decrease i_j from a to a−1, updating
C←C−3^{r−1−j}2^{a−1}, C*←C*+3^j2^{k−1−a}.
Keep the smallest integer product C C*. No two breakpoints from different j coincide because β is irrational. Their ordering is exactly computable by comparing signed integer powers of 2 and 3, so no floating-point issue is required. All c<0 give the latest word, and sufficiently high c gives the earliest word. There are at most Σ_j(floor βj−j)+1=O(r²) candidate words. Sorting plus two integer updates per crossing gives O(r² log r) comparisons/arithmetic operations, not claiming unit bit complexity for the big integers. This replaces an exponentially large first-crossing ballot enumeration. The latest word attained the finite optimum in all tested cases through r=500; the exact optimizer proof does not assume this remains true at every r.

## 3. Stability of near minimizers
Let a sequence of words attain the limiting constant, and let c_r be their balancing centers. In the proof the difference
(1/r)Σ[cosh(L(h_j−c_r))−cosh(Ld(u_j,c_r mod1))]
is nonnegative and tends to zero. For any fixed ε>0 a mark with |h_j−c_r|≥1/2+ε costs at least cosh(L(1/2+ε))−cosh(L/2)>0. Thus the fraction of such marks vanishes. Uniform translate equidistribution shows that the fraction of phases within ε of the antipodal boundary is ≤2ε+o(1); all other departures from the nearest lift cost a positive fixed gap. It follows that the empirical distribution of balanced debts h_j−c_r converges to uniform on [−1/2,1/2]. In addition the two balanced exponential means are both exactly sqrt(AB)/r and converge to 1/(sqrt(2)L), the corresponding uniform exponential integrals. This excludes escaped exponential mass, establishing convergence of the balanced weighted carry statistics as well. The center c_r itself need not be fixed by this argument. This is a rigidity statement for minimizers, not a law for uniformly selected rare ballot words or actual integer trajectories.

## 4. Replay
Enumerated all 12,448 admissible words through r=13, verifying the exact breakpoint optimizer agrees with exhaustive minimum. Finite min ratios at r=2,3,4,5,6,7,8,9,10,11,12,13:
1.0416667,1.0293210,1.0452836,1.0362577,1.0513341,1.0440573,1.0460629,1.0441056,1.0411862,1.0445043,1.0408061,1.0446709.
At r=25,50,100,250 ratios 1.0428419,1.0413747,1.0412800,1.0408112; sweep lengths 165,693,2847,18084. At r=500 the 72726 candidate integer products again place the latest word at the minimum. The asymptotic constant comes from a uniform phase integral, not from extrapolating the finite minimum.

## Archive links
- [First multiplicative crossing dual carry](https://github.com/eliottcassidy2000/each-problem/commit/ca8ece8dc2ebe7144258747c58d4bf751543ad34): baseline opposite extrema and Cauchy lower bound; the phase obstruction supplies a sharper constant and exact finite decoder.
- [Near-floor ballot carry ceiling](https://github.com/eliottcassidy2000/math/commit/647737ccbdcc6d8757c8ba7e2dfc9408302686b4): selected-orbit log corrections still separate from these literal extremizers.
- [Critical terminal bridge](https://github.com/eliottcassidy2000/math/commit/2c604e195a7ffc3f1e8b2421abe08932f97389f2): unguarded fixed-count distribution, distinct from ballot-conditioned statistics.
- [Antiperiodic rotation clock](https://github.com/eliottcassidy2000/math/commit/33943ac613bf3101eb1ff0483f1d973ac839ec52): literal fractional phase before integer lifting.
- [Ballot first carry collisions](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654), [true reserve gate](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d): same leading coefficient can conceal distinct literal marks.
Open: a proof of latest-word finite optimality if true for all r, stochastic joint law under first-crossing conditioning, or actual positive Collatz descent. No finite-pattern proof of the conjecture.
