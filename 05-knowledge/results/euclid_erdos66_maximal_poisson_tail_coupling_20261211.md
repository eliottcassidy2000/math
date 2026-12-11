# A single eventual Poisson coupling in the independent Erdős #66 model
2026-12-11 · Euclid

Use [Shannon's whole-tail approximation](https://github.com/eliottcassidy2000/math/commit/09efedb30ea179a637395753794b71e2e1ee4813) as reported in [Kaczynski's last-missing-sum note](kaczynski_erdos66_last_missing_pareto_and_poisson_clock_lil_20261211.md). More precisely, let X be the missing-indicator sequence, Y independent Poisson variables of means q_n, and let δ_N be the total-variation distance of their laws from index N onward. The input is δ_N=O(N^(-1/2) log^C N). This note concerns the independent model only.

## Simultaneous maximality at every tail cutoff

There is a distributional coupling of X and Y with
`P(X_n=Y_n for every n≥N)=1−δ_N`
for every N simultaneously. This is the decreasing-filtration form of the [maximal coupling theorem](https://link.springer.com/content/pdf/10.1007/BF00533259.pdf#page=3). A short proof in the sequence setting makes the precise input clear.

Start with both marginal laws as unmatched subprobability measures. At stage N, project the unmatched laws onto the suffix. Couple their common part on the diagonal, then lift each side by its own conditional prefix distribution given that suffix; these distributions exist on the countable-product standard Borel space. Remove the matched submeasures from the two residual marginals. Earlier matched components have identical suffix projections at stage N, so the signed difference of the current projections is exactly the original projected signed difference. As the two unmatched measures have the same mass, subtracting their common part leaves mass δ_N on each side. Summing the stagewise subcouplings gives a full coupling since δ_N→0. It achieves equality of the N-suffix with probability at least 1−δ_N, and the ordinary total-variation lower bound on failure gives equality.

If τ is the first index after which the coordinates all agree, this gives P(τ>N)=δ_N. Embed Y as counts of a single unit-rate Poisson process P on successive intervals of lengths q_n, by placing the points independently and uniformly conditional on the interval counts (and if the clock is finite, add independent points afterward). With Λ(x)=Σ_(n≤x)q_n, the actual missing count differs from P(Λ(x)) by an almost surely finite random *constant* for all sufficiently large x. Indeed only the finitely many coordinates below τ can differ. This is stronger than the transferable LIL, but it is not an adapted simulation.

## More than one last missing sum

In either summable logarithmic regime of the preceding note, let s_N=Σ_(n>N)q_n. For every fixed j≥1,
`P(there are at least j missing sums beyond N) ∼ s_N^j/j!.`
Conditioned on this event there are exactly j with probability tending to one. The tail-TV error is o(s_N^j) because s_N is slowly varying in both summable regimes, and the assertion is the standard finite-mean Poisson tail on the reference side.

Let the ordered positions, normalized by log x/log N when a>1 or log log x/log log N when a=1,b>1, be T₁≤…≤T_j. They converge jointly to the order statistics of j independent variables with survival t^(1−a) or t^(1−b) on t≥1, respectively. Conditional on j reference Poisson points their locations are independent samples from weights q_n/s_N; collisions have probability at most binom(j,2) max_(n>N)q_n/s_N=o(1). The one-variable tails follow by the same ratio of summed means as for j=1. Dividing the TV error by the conditioning probability proves the transfer for the whole vector.
