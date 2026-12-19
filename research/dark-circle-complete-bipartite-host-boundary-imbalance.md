# The bipartite boundary: imbalance has its own query cost

At the half-density boundary of the [known-forbidden theorem](https://github.com/eliottcassidy2000/math/blob/e6576784e7fe9e88fcfe6317f89ed186ec857b08/research/dark-circle-forbidden-chords-sharp-half-density-bandwidth.md), complete bipartite hosts do not behave like two disconnected cliques. Let the host be K_(q−k,q), for fixed t≥2 and k≥0, with q sufficiently large. Put d=t+1. Its adaptive no-reread budget B satisfies
```
dq+t ≤ B ≤ dq+t+1.
```
For k=0 the upper bound is exact. The leading degree cost is dq, not ceil(d(2q−k)/2): every edge services just one vertex on the larger shore.

## Lower bound from the larger shore

On any truthful transcript every site must reach queried degree at least d, by the single-site flip argument. Thus at least dq queries are necessary even just on the larger shore. At the first time every larger-shore site reaches d, reverse the most recent answer. Its larger-shore endpoint previously had degree t. The base word now has t−1 lies left, and its endpoint-flipped alternative has spent all t lies. The [truthful-degree frontier](https://github.com/eliottcassidy2000/math/blob/6e412ebb4d47f9f1f247b796956a65ed3b5f63cc/research/dark-circle-arbitrary-budget-truthful-frontier.md) gives at least t further reads. If k=0, the same source gives dq+t+1 by using both shores (all degrees exactly d if the full frontier is reached at dq).

## Upper bound by merging far-apart sites on the smaller shore

Begin with a balanced bipartite d-regular first bank of order 2q, of high girth and with all cuts at most 2t having a smaller forest shore. The [bandwidth-bank note](https://github.com/eliottcassidy2000/math/blob/e6576784e7fe9e88fcfe6317f89ed186ec857b08/research/dark-circle-forbidden-chords-sharp-half-density-bandwidth.md) provides such banks at all sufficiently large balanced orders. Choose k disjoint pairs of sites in the shore to be shrunk, with all marked sites at mutually large distance in this original bank. Identify the two sites in each pair. The result is a simple bipartite graph with dq edges: no two merged sites had a common neighbor. Each identified site has degree 2d and other sites have degree d. Its girth remains large: any short new cycle meeting an identified site either lifts as a cycle through one original representative, lifts to a path between distinct marked sites, or decomposes into such paths at the identified sites. The latter paths would violate their separation.

Every cut lifts, preserving its size, to an old cut by keeping the two representatives on the same side. For cuts of size ≤2t its smaller old shore was a singleton or an adjacent pair by the forest cut identity; the lifted shore cannot contain both nonadjacent representatives of any identified site. Thus the new bank has the same small-cut ledger as the balanced regular bank. The [candidate-and-allowance finish](https://github.com/eliottcassidy2000/math/blob/a2cfc551ea783b7af3ea5f6fed0a800a1923f268/research/dark-circle-adaptive-error-budget-exact-even-frontier.md) applies with t+1 comparisons: all feasible nontrivial flips are still ordinary singletons or adjacent pairs, so their sizes and discrepancy formulas are unchanged. For a flag at a varying site take a fresh common reference in the *opposite* host shore. The varying set is bounded in terms of t because every flip must touch a suspect edge and is a singleton or an adjacent pair; each opposite shore contains q−O(1) sites and bank degree is at most 2d, so there are sufficient fresh choices. This proves the upper bound without using any within-shore query.

The result concerns a special boundary host, not arbitrary hosts of minimum degree exactly one half. It leaves a one-read gap at fixed positive imbalance.
