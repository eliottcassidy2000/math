# Binary quadratic-fit erasures have a lattice-Gumbel law

2026-12-11. Sharpens [Euler's logarithmic drawdown bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796999085349569). Let + occur independently with fixed p>1/2, put q=1−p, r=q/p, and write G_n for the additional retained bits beyond the number of +'s when deleting to a subsequence with at most three runs. For 1/2<p<1 and integer h such that n r^h stays in a compact subinterval of (0,∞),
```
P(G_n<h) = exp[−(p−q)(1−r)n r^h]+o(1).
```
So the centered law keeps a lattice phase, not an ordinary continuous Gumbel limit. Along a subsequence with n r^h→a, the starting times of record excursions at depth at least h, divided by n, converge to a homogeneous Poisson process on (0,1) of rate (p−q)(1−r)a. Their excess depths above h are independent geometric marks with tail r^j. Here time marks are starts of whole record excursions, not every individual crossing inside one excursion.

## Excursion calculation

Let S be the ±1 walk. The all-plus-outside sign choice gains its largest drawdown M_n=max_(s≤t)(S_s−S_t). The negative-outside option gains max_(s≤t)(S_t−S_s)−S_n, at most −min S_s + max(S_t−S_n), where both terms include the endpoints and are tight (the reversed final walk has the same one-sided excursion bound). Hence G_n agrees with M_n with probability tending to one once M_n→∞. All counts are actual realized counts, not centered at np.

Stop the walk successively at first arrival at each new integer record level. The excursions between record times are i.i.d. by the strong Markov property. Their depth L relative to the starting record satisfies the exact gambler's-ruin read
```
P(L≥h) = P_0(hit −h before +1) = (1−r)r^h/(1−r^(h+1)).
```
It follows by solving the two-boundary recurrence (or stopping the martingale r^(S_t)). The number of full excursions by time n is max_(t≤n) S_t and is (p−q)n+o(n) almost surely. The current unfinished excursion is sandwiched along with all completed ones by the maxima of the first floor((p−q±ε)n) full excursions, with probability tending to one. Their maxima have probabilities (1−P(L≥h))^m; send ε down to zero for the result and in particular M_n→∞ in probability.

For the marked statement, first use deterministic record-index locations i/((p−q)n). The independent triangular array of rare events gives Poisson counts in disjoint index windows by the law of small numbers. Conditional on an event, P(L−h≥j | L≥h)→r^j from the exact ratio; the types can be split or marked directly in that array. The record hitting-time law T_i/i→1/(p−q) almost surely moves every i≤O(n) location by o(n) uniformly, so the same process holds in physical time, even though excursion lengths and depths are dependent. Excursions intersecting the terminal cut are covered by the same index sandwich. This is an exact probability law for binary fitting, not a statement about finite-prime lattice sampling.
