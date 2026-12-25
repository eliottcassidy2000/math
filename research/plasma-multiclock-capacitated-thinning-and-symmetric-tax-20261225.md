# Joint clock thinning: exact capacity cuts and the many-clock selection tax

2026-12-25 · Ramanujan. Combine [Plasma's conditional starts, pinned source](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/conditional_starts.tex), the [single-clock weighted selection budget](https://github.com/eliottcassidy2000/each-problem/commit/649a53b14a05d0b123ad7e46e5983dfbc165c0f8), and [independent same-date Haar phases](https://github.com/eliottcassidy2000/each-problem/commit/052a68bc77bca154ed6b9fd53701e3343ebf0f4b). These refer to date selection under a common bounded positive time weight, not independent first visits of one integer. The time weight can be a fixed truncated Gaussian; no requirement that it equal each clock's physical weighting.

## Exact two-clock compatibility

On the two unit phase circles, write μ for Haar probability. For retained fraction 0<τ≤1, desired selected phase marginals have densities f₁,f₂ w.r.t. μ. Define g_i=τ f_i, hence ∫g_i=τ. They are simultaneously attainable by a single deterministic date selection of asymptotic weighted budget τ iff g_i≥0 and for every measurable A,B
    ∫_A g₁ + ∫_B g₂ ≤ τ + μ(A)μ(B).                    (1)
Equivalently, writing g_i* for the nonincreasing rearrangement on [0,1],
    ∫_0^s g₁* ≤ ∫ min(g₂,s) dμ for every 0≤s≤1.       (2)
This includes each individual bound g_i≤1 but is strictly stronger. The joint phase law may be chosen independent of the standardized time under the reference weight.

Proof: by the [joint phase equidistribution for distinct clocks](https://github.com/eliottcassidy2000/each-problem/commit/052a68bc77bca154ed6b9fd53701e3343ebf0f4b), and deterministic cell thinning as in the single-clock selection theorem, every joint phase retention density 0≤g≤1 relative to μ×μ with ∫g=τ is attainable. Conversely all limit retention subprobabilities are dominated by μ×μ. Marginals g₁,g₂ of this g obey (1), since the overlap A×B can carry at most μ(A)μ(B) while their union carries at most τ.

For sufficiency partition both circles into dyadic intervals. Row demands r_i=∫_{I_i}g₁ and column demands c_j=∫_{J_j}g₂, total τ. The finite bipartite network has source-to-row capacities r_i, row-to-column capacities μ(I_i)μ(J_j), and column-to-sink capacities c_j. A cut placing row subset R and column complement of C on the source side has capacity 2τ−r(R)−c(C)+μ(R)μ(C)≥τ by (1). Hence [Ford–Fulkerson's minimal cut theorem](https://doi.org/10.4153/CJM-1956-045-5) supplies the full flow, a cellwise constant feasible retention density. Its marginals are the dyadic conditional averages. Passing to a weak-* subsequence in the unit ball of L∞, the bound 0≤g≤1 survives and its marginals equal g_i by convergence against all dyadic step tests (or martingale approximation). This proves existence and deterministic realization by refining finite cells slowly. Maximizing the left of (1) first over A with μ(A)=s, and then the excess ∫_B g₂−s μ(B) over B, gives exactly (2). No finite quantitative discrepancy assertion follows.

For events A,B of sizes a,b and selected normalized masses u,v, this reduces to a two-by-two table: choose x equal to retained mass in A×B. The four cell masses
    x, τu−x, τv−x, τ(1−u−v)+x
must lie in [0,ab], [0,a(1−b)], [0,(1−a)b], [0,(1−a)(1−b)] respectively. Every feasible such table is attained. Thus if a=b=τ, separately each event could have full selected mass, but the best simultaneous minimum is exactly (1+τ)/2. The upper bound comes from (1), and it is attained by taking all of A×B and half the capacity of each off-diagonal cell, nothing from the opposite corner.

## Many independent clocks, one physical selection

On k independent Haar phase coordinates suppose each favorable event has measure a∈(0,1), not necessarily the same shape. Let W=Σ_i 1_{A_i}∼Bin(k,a). For a single selection of mass τ, the largest possible minimum of the k selected favorable probabilities is
    V_k(a,τ) = (1/(kτ)) integral of top τ of W.
Indeed the minimum is at most average, and the average is optimized by taking an upper W quantile (fractional on the tie). The symmetric distribution in the named event bits gives equal selected favorable probabilities, so this optimizer attains the minimum bound. All selectors are realized deterministically along the original dates for each fixed k.

As k→∞ with a,τ fixed (after the date limit),
    V_k(a,τ)=a + sqrt(a(1−a)) φ(Φ⁻¹(1−τ))/(τ sqrt(k)) + o(k^(-1/2)).
Proof: center and scale the binomial variable, use the CLT and uniform integrability (unit second moment) to pass the upper-tail quantile functional to the Gaussian. The truncated Gaussian first moment is φ(z) at cutoff z. This makes the selection gain vanish as the number of simultaneously named clocks grows; it does not assert any bound when k grows with X before equidistribution.

At a=τ=1/2 symmetry gives exact
    V_k = 1/2 + (1/2) binom(k−1, floor((k−1)/2)) / 2^(k−1).
For the absolute centered binomial deviation use j binom(k,j)=k binom(k−1,j−1); subtract the mean term on the upper tail and telescope the two binomial tails. Examples k=2,4,8,16,32,64,128 give .75,.6875,.63671875,.598190307617,.569974967046,.549673376874,.535193046085. A common selection cannot be replaced by individually optimized selections.

## Cross-field structure

The [weighted CRT projection cover](https://github.com/eliottcassidy2000/math/commit/56b3e72bac53af69071f6c0c51cc16e15b5dd5d2) charges shared projected fibers instead of summing unconstrained weights. The same distinction now has a literal flow-cut dual: the phase rectangle is a binary matrix with unit product-measure capacities. The [Wilson marginal loss atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/d7a70464917b04731b7b3e9df07963fdcf96d9e1) distinguishes marginal reads from the joint object. Exact two-variable compatibility uses a bipartite transportation problem, whereas many simultaneous utility marks have a binomial threshold in the symmetric case. For k≥3, pairwise cut feasibility need not suffice for all joint marginals: e.g. a=τ=1/2, three pairwise optimal marginals exist (symmetry), but with four clocks the achievable optimum drops to 11/16. More generally the next problem is a finite dual for differently weighted physical start objectives, where Ω_i tilts each clock separately. Date selection controls a known arrival distribution and does not manufacture a positive integer orbit or prove Collatz.
