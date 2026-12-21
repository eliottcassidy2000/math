# Exact mixed-fault readout with bounded-span intervals

This fills the mixed lies-and-erasures range between the [raw endpoint/gap budget](https://github.com/eliottcassidy2000/math/blob/00fe85907efa2977f9f8730cf808ef11c5003215/research/heraclitus-gilbreath-3714-isolated-pair-noisy-budgets.md), [Littlewood's saturated span theorem](https://github.com/eliottcassidy2000/math/blob/3f73fade8f11fd71df42783b90e2db74449d784a/research/littlewood-gilbreath-span-lie-exact-apex-bank.md), and [Neményi's larger-span comparison](https://github.com/eliottcassidy2000/math/commit/dd362cd8ebde120196a9350534bdd9a27e591090). An interval query returns the XOR of at most s consecutive half-gap parities as one supplied bit. Individual endpoints remain available. A query may not be repeated.

Let the target be a known constant plus the parities of m selected gaps, the last at the right boundary of the target tape. Suppose the first selected endpoint is more than s positions from the fixed anchor and selected gaps differ in index by at least s+2. Write q=2e+r+1 for e silent errors and r announced erasures. If **q≤2s**, the exact fixed count is **(2q−1)m**, and the least physical lookahead is **max(0,q−s−1)**. If q>2s+1 even arbitrarily much lookahead fails. For the saturated case q=2s+1, Littlewood's stronger spacing hypothesis (indices differ by more than 3s+1) gives (4s+3)m with exactly s lookahead; the same proof works for any mixed faults of that distance, not just s lies.

## Proof with both budgets tight

For a fixed bank, distance q between measurement words with different targets is necessary and sufficient: erase up to r disagreements and distribute up to e others to each explanation. Measurement distance under a change of endpoint bits is the number of queried edges crossing the corresponding cut in the path-power graph with a known root and endpoint spokes. Every freely assigned parity tape is physically possible under the prior append cap, using gaps 1 or 2. Thus every singleton selected endpoint cut must contain at least q queried edges. For one selected gap only its direct edge can be counted twice, and no allowed edge meets selected endpoints in distinct pairs given the spacing. This forces at least (2q−1)m reads. If even the full bank's final singleton has degree smaller than q, a single common corrupted transcript prevents adaptive success as well. That degree is s+1+min(lookahead,s), proving the claimed lookahead lower bounds and impossibility for q>2s+1.

Choose exactly L=max(0,q−s−1) right lookahead vertices (so L≤s−1). For a selected edge with terminals a,b, use the direct query and q−1 two-query routes. Use the known root or a common ordinary neighbor as a route's middle. With these margins there are at least (s−1)+L ordinary common neighbors (s−1 on the left, at least L on the right) plus the known root. The q routes for each pair can be taken physically edge-disjoint across all pairs: all their edges meet a terminal of their own pair and no edge meets terminals in distinct pairs. If a route contains an erasure, its parity is marked erased; a silent error affects at most one surviving route. Therefore q path answers recover the pair's parity. XOR over the pair readings to obtain the target. This meets both lower bounds simultaneously.

## Certified widths with span two

The fixed anchor, support sets and all four cap checks come from the [3,714-gap replay](https://github.com/eliottcassidy2000/math/blob/a9d882f3aa4ed8f819aef0fc4a9099d51e5d09b0/research/littlewood-gilbreath-full-grandparent-3232-and-four-read-apex.md); the four selected-gap counts at widths 3,546 / 3,674 / 3,706 / 3,714 are 2 / 4 / 8 / 16, with minimum spacing at least eight.

| Faults | Physical lookahead | Fixed reads |
|---|---:|---|
| One silent error or two erasures | **0** | **10 / 20 / 40 / 80** |
| One silent error plus one erasure, or three erasures | **1** | **14 / 28 / 56 / 112** |
| Two silent errors, one silent error plus two erasures, or four erasures | **2** | **22 / 44 / 88 / 176** |

The table is for the separate normalized apex parity readout. The original prime-2 wall on that certificate still takes zero appended reads. No statistic of arbitrary consecutive primes is inferred.
