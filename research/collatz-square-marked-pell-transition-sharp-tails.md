# Pell first-drop transition: uniform error and sharp deviation tails

Use [the square-marked Pell bank and credit](https://github.com/eliottcassidy2000/math/blob/cd30140db3001ec4a766e54a9c7b57146ea967e0/research/collatz-square-marked-pell-ladder-first-drop-phase.md). At rung k≥12 both length-32 joins remain fixed. On a complete exponent bank sufficiently high to make coefficient crossings actual, all r extra parity words occur exactly once. Let A=a_k=k log₂(9/8)+log₂(3/8), c=log₂3, μ=1−c/2, σ=c/2. Use loss steps Y=1 (even) and 1−c (odd), equally often, and S_j their partial sums. The exact survivor fraction is P(max_(j≤r) S_j<A). The comparisons never tie in the marked problem because the two powers defining an equality have different prime supports.

## Gaussian with a uniform rate

Uniformly in k≥12, the survivor fraction equals

    Φ((A−μr)/(σ√r)) + O(r^(−1/2)).

Here is why the full maximum, rather than merely the endpoint, has that rate. The gap max S_j−S_r is the largest negative reversed suffix sum. For any sufficiently small positive θ one has E exp(−θY)=q<1. The chance that a suffix of length greater than r/2 is negative is at most Σ_(j>r/2) q^j. The maximum negative suffix among the shorter ones, W, depends only on the last half of the tape and has bounded mean by the same exponential bound. Condition on that half. The first half sum is an independent scaled binomial, so the chance that S_r is within W below A is at most C(1+W)/√r: an interval of length W contains at most 1+W/c possible endpoint values, each of mass O(r^(-1/2)). Averaging shows that the endpoint law overcounts survivors by O(r^(-1/2)), uniformly in A. Berry–Esseen for the bounded steps gives the stated error.

## Sharp tails at proportional positive credit

Put a=A/r, p=(1−a)/c and J(a)=p log(2p)+(1−p)log(2(1−p)), with natural logs. Uniformly on any compact subinterval of a in (0,μ),

    survivor fraction ≍ r^(−1/2) exp(−r J(a)).

Uniformly on any compact subinterval of a in (μ,1),

    failure fraction ≍ r^(−1/2) exp(−r J(a)).

For the lower-credit range, the endpoint binomial tail supplies the upper bound. For the lower bound retain just the integer odd count giving the nearest endpoint strictly below A. Its total B=S_r satisfies B=ar+O(1)>0. Among all rotations of any word of this weight, at least B of the r cyclic starting positions have nonnegative prefix sums in the *reversed* tape. To see it, lift the reversed word periodically to a walk R_j with R_(j+r)=R_j+B. Let M_j=min_(i≥j) R_i; it shifts by B per period, is nondecreasing, and each positive increment is at most one. A positive increment implies R_j=M_j, hence that starting position is good. This proves the claim even when the word itself has a shorter period (count marked starting positions). By reversal and rotation invariance under the fixed endpoint, at least B/r of the chosen tapes then have all original partial losses ≤S_r<A. Stirling gives the lower bound on their common endpoint mass.

For the upper-credit range, the endpoint failure mass supplies the lower bound, again by Stirling. For the opposite bound choose the positive exponential tilt θ with (log E exp(θY))'=a. Its moment m=E exp(θY) is >1 since Y has positive mean. For each j, Chernoff gives P(S_j≥A) ≤ exp(−r J(a)) m^(j−r). The contribution of j≤(1−δ)r is exponentially smaller for any sufficiently small fixed δ>0. On the remaining times, the endpoint odds threshold is uniformly bounded inside (0,1/2). Stirling and a geometric binomial-tail ratio give the extra factor O(r^(-1/2)), uniformly, with the same exponent upper bound obtained from that fixed tilt. Summing m^(j−r) completes the proof. Compactness of the specified a ranges makes the constants uniform.

The three transfers are a one-sided boundary from the marked Gilbreath construction, a cyclic rotation witness as in the tournament cut clock, and the whole-tape versus local-test distinction from the nine-clock. These count exact finite banks of starters. They do not bound an arbitrary fixed seed or prove descent. Fixed k corresponds to a→0 and is outside the proportional-credit tail theorem.
