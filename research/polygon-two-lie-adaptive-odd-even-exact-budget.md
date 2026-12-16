# Two lies on polygon interval banks: odd and even feedback laws

In the [polygon interval-read model](https://github.com/eliottcassidy2000/math/blob/e4457d55628f9e3d1b4cf3b907ad7b55885cb77b/research/polygon-interval-parity-exact-fault-budget.md), each band is constant except possibly one, whose nonconstant part is a proper cyclic interval. A query reads whether its two endpoints disagree; it is a distinct unordered pair in its band, with no rereads. The all-constant state has all-zero replies. With **two** wrong replies, put (B=sum_i lceil 3n_i/2ceil), where (n_i) are the band sizes. The exact adaptive worst-case price is:
```
any band n_i<6: impossible;
all n_i even:  B+3;
any odd n_i:   B+2.
```
The fixed price is (sum_i(2n_i+lceil n_i/2ceil)) by the previous theorem. The new law recovers [Euler's 12-read hexagon](https://github.com/eliottcassidy2000/math/blob/4483bd60405a7ce83bc51c29c52529cfbff96610/research/polygon-hexagon-two-lie-adaptive-budget.md) and gives **13 for the heptagon**. This is the interval-read model, not yet a literal Collatz table bank.

## Lower bounds

On the all-zero branch each site must receive at least three incident reads, or the singleton nonconstant alternative survives with at most two lies. Thus the first time q when all sites have degree three or more satisfies q≥B. Change the reply on that last edge to 1. Zero survives with one remaining lie, and a singleton at a vertex that just reached degree three survives with no lies. One more read cannot distinguish them. This proves B+2.

If all bands are even and q=B, each measured graph is 3-regular. Changing the last edge uv to 1 keeps both singleton alternatives at u and v with no lies left. Fresh edges can never touch both. With only two further reads, if the first is answered zero it eliminates at most one of the singletons, leaving a truthful alternative against zero with one remaining lie and only one read. If q≥B+1 the previous two-read lower bound already gives B+3. The infeasibility at n≤5 follows by allowing the common noisy transcript of the full bank and a singleton.

## Full base bank: B+3

Read all perimeter edges and a minimum cover in the longest-chord graph per band. At even n this cover is a matching; at odd n it is a matching except at one marked site of long degree two. The base cut of an interval of size s≤floor(n/2) is 2+s plus one if it contains an odd band's mark. Thus after reading the base, zero ones certifies zero, and three or more certifies nonzero.

* With one positive edge, each viable alternative is an unmarked singleton at one endpoint of the edge, with its lies spent. Zero has one lie left. Test one fresh edge incident to one candidate. On a positive answer, test a second fresh edge at that candidate. On zero, eliminate it and test the other candidate twice. At most three emergency reads suffice. A fresh edge cannot touch both because their joining edge was queried.
* With two positives in the same band, a viable alternative crosses both edges. It is either a singleton (needing two emergency crossings if unmarked, one if marked) or an adjacent pair (needing one). If the positive edges are disjoint, ask one fresh edge at each endpoint of the first positive; the pair's internal edge is a perimeter edge already used. If they meet at an unmarked u, its two queried neighbors cannot be adjacent, so every viable interval contains u; two fresh reads at u suffice. If they meet at the mark, there is at most the marked singleton and the pair of its two longest-chord neighbors; ask one fresh crossing for each. Two positives in different bands leave no viable interval.

## Odd reserve: B+2

Select one odd band, mark 0 via its longest-chord cover, and reserve the two perimeter edges 0↔1 and 0↔−1 there. Read all other base edges, using B−2 reads. There are four emergency reads available. Let M={0,1,−1} in the reserved band. Its prefix degrees are two on M and three elsewhere. No edge of the triangle on M has been read.

For intervals of size s≤floor(n/2), at most one reserved perimeter edge crosses unless the interval is {0}. Consequently:
* Cut size two occurs precisely at the three singleton states on M.
* Cut size three occurs at other singletons and the pairs {1,2} and {−1,−2}. Those pairs have their internal perimeter edge already read.
* Cut size four can also occur at size three, but only away from 0. An unused longest chord at a site other than 0 exists (only one of the two possible longest chords was bought there); such a chord crosses every proper interval of size at most three containing that site.

### Zero or one positive before the emergency

With zero positives, only the three singleton states on M are viable, and they have spent both lies. Read the reserve triangle. Zero can explain at most two positives, whereas each singleton has exactly two. In the ambiguous case of two positives, their common endpoint names the singleton and zero has spent both lies: one fresh edge at that endpoint decides.

With one positive e=uw in the reserved band, every viable interval crosses e. At most one surviving candidate has a lie remaining: a singleton at a site u of M. If there is no such site on e, all candidates are truthful, and every candidate has size at most two, with any internal pair edge already used. Two fresh edges at u and two at w give each candidate at least two positives versus at most one for zero.

Otherwise, every truthful candidate avoiding u contains w. Such candidates consist of a singleton and at most one size-two pair. Pick two fresh edges at u whose far endpoints avoid these candidates altogether; also keep a third such edge in reserve. This is possible since u has n−3≥4 fresh neighbors, w is already queried, and at most one additional neighbor is prohibited. Any candidate containing u crosses all these edges (internal pair edges were queried). Two positives prove nonzero. Exactly one positive leaves only zero and the u-singleton, with no lies left, so read the third u-edge. Two zeros eliminate every candidate containing u, so use two fresh edges at w; these cross all remaining truthful candidates. At most four reads are used.

### Two positives before the emergency

Zero is now truthful, so the task is to hit each candidate more times than its remaining lie budget. A singleton in M hit by both observed edges needs three emergency hits; if hit by exactly one it needs one. Every other candidate crosses both positives, needing two hits if its prefix cut is three, and one if that cut is four.

* **Disjoint positive edges.** Take two fresh reads at each endpoint of the first positive edge. For a candidate with cut three, both reads at its contained endpoint cross (any internal pair edge was already read). For a pair with cut four, at most one of those two edges is internal; for a triple with cut four, it avoids 0, so choose one longest fresh chord at each nonzero endpoint. If only the second edge meets M, interchange the edges. If both meet M, use the fresh triangle edge between those sites as one of the queries from the first site, in addition to a longest fresh chord if needed. This hits the additional viable singleton on the second edge. The triangle chord has length at most two, so it is distinct from the selected longest chord.
* **Positive edges share u∈M.** Use three fresh u-edges. These hit u three times, every cut-three candidate containing u at least twice, and any other candidate containing u at least once. A candidate excluding u must contain both of the other endpoints. When u=0 those endpoints are its two longest-chord neighbors, and only their adjacent pair can have cut at most four. When u=±1 one endpoint is its outward perimeter neighbor and one its longest-chord neighbor; they are at distance at least two, so there is at most one candidate interval, a triple if their distance is two. Either candidate needs just one fresh crossing, chosen not at u; it uses the fourth read.
* **Positive edges share u∉M.** Use two fresh u-edges, including a longest one. These suffice for all candidates containing u. Ask a fresh edge from each of the other endpoints v,w, to cover any surviving singleton at either site in M. Require a longest fresh edge from whichever of v,w is not 0 (one always exists); choose the other fresh edge distinct. Any remaining interval contains both v,w. A cut-three pair has its internal edge already used, so both queries cross, and a cut-four interval is crossed by the longest query.

More than two positives already excludes zero. If positives lie in a non-reserved band, use the full-base rules there. Two positives split between bands can leave only a truthful singleton of M touching the reserved-band positive (there is at most one such site), which one fresh edge detects. These rules prove the mixed-band upper bound too.

The mathematical difference at two lies is that an odd band's marked long-cover site supplies a *three-site reserve*: freeing two short edges creates a fresh triangle. This saves one adaptive read relative to the all-even case. Only the emergency chords actually needed by the chosen transcript have to be realized in a physical arithmetic implementation, but this proof does not supply that realization.
