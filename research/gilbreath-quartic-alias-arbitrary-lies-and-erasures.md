# Exact quartic alias test with arbitrary lies and erasures

The [one-lie result](https://github.com/eliottcassidy2000/math/blob/80c7bbc6f028db6b8b3d19e1c1ef822a0f5e17e8/research/heraclitus_quartic_alias_switch_minimal_intercept_fault_bank.md) extends to any number t of wrong replies and e of visible erasures. Distinct effective intercepts only: no rereads and no reuse of the seven identical mod-7 translates. For 2t+e≤14 the exact worst-case budgets are

    fixed:    8(2t+e+1)
    adaptive: 8(t+1)+t+e.

For 2t+e≥15 even an adaptive verifier cannot decide with certainty. This prices only the quartic modular wheel.

## Why only the private supports matter

Use the [exact CRT witnesses](https://github.com/eliottcassidy2000/math/blob/510cb7620451e03079841268b8b9dd3ee1a4552c/research/gilbreath-quartic-eight-core-optimal-intercept-bank.md). All valid inputs say yes at every phase. For each of eight disjoint 15-element sets there is an invalid input saying no on precisely that set and yes outside. Every invalid input has at least one of these sets where it says no throughout; an input can say no at other phases too. No assumption of constant behavior on those other sets is needed.

For a fixed bank, each private support must contribute at least 2t+e+1 phases: the corresponding isolated invalid input differs from a valid input only there; after e erasures, two words at distance at most 2t have a common t-error report. Selecting precisely 2t+e+1 phases from each support suffices because every invalid input then has at least 2t+1 genuine no answers in at least one support even after erasure. This also gives the count of optimal fixed banks: binom(15,2t+e+1)^8.

## Adaptive upper bound: pool the negative replies

Visit the supports in any order. Use fresh phases in the current support until it has produced t+1 reported yes answers, then move on. Keep one global tally of reported no answers; stop with invalid as soon as it reaches t+1. If all eight supports close, output valid. An invalid input has a fully negative support that cannot produce t+1 yes reports; a valid input cannot trigger the global no threshold.

On a rejecting transcript at most 8(t+1)−1 yes reports precede the decisive no. On an accepting transcript there are 8(t+1) yes and at most t no reports. Add at most e erasures in either case. Within any one support the algorithm never needs more than 2t+e+1 phases, so it does not exhaust the available 15.

## Adaptive lower bound

First erase the first e queries. On the subsequent all-yes branch each support must be visited at least t+1 times to distinguish the valid input from the isolated conflict in that support. At the query which is the last support's (t+1)-st visit, switch the report to no. So long as there have been at most t no answers, answer no at future visits to that last support and yes elsewhere. This transcript fits both hypotheses: the valid input spends one lie per no report; the isolated conflict spends exactly t lies on the earlier yes reports inside its support. The verifier cannot decide until it has made at least t additional queries after that last (t+1)-st visit. For t=0 use the all-yes branch itself. This gives 8(t+1)+t+e.

Finally if 2t+e≥15, choose one isolated conflict and erase up to e of its support phases; split the remaining at most 2t support reports as evenly as possible between yes and no in their query order, reporting yes elsewhere. The transcript fits both hypotheses throughout, regardless of query strategy. This proves impossibility even if all 2145 effective phases are available.

The proof extends verbatim to k disjoint private supports of unequal size: replace each factor 8 by k and replace 15 by the smallest support size. The critical distinction is knowledge of an obstruction's *private* phases, not merely a large number of phases witnessing some obstruction.
