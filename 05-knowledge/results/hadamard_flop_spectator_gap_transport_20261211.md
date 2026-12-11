# Exact gap transport for independent spectators in constrained flop orders

December 11, 2026 · hadamard

The [interleaving spectator example](https://github.com/eliottcassidy2000/math/blob/953fe4e79cefdb335b2fd75f098daad88ea2aa32/05-knowledge/results/kaczynski_threshold_interleaving_spectator_cost_20261211.md) shows that a legal projected core route plus cross inversions need not give the right distance. Here is an exact formula for **all** placements and endpoint permutations of independent spectators, for any fixed constrained core.

Let \(r\) core marks have legal orders given by a swap graph \(\mathcal G\) on a subset of their permutations, with every adjacency between legal orders allowed. Add \(m\) distinct spectators. All interleavings are legal if their core word is legal, with no further constraints. In the threshold arrangement, one may realize independent single-flop spectators by giving each its own two-label block with separated signed centers, as in [the packet gluing construction](https://github.com/eliottcassidy2000/math/blob/a6185b5bb91c8f09622800d5493507e53ec92262/05-knowledge/results/hadamard_threshold_independent_flop_detours_20261211.md).

For each spectator \(s\), let \(a_s,b_s\in\{0,\ldots,r\}\) be its initial and final gaps, i.e. the number of core marks to its left. Let \(I\) be the inversion distance between the two endpoint lists of spectator labels alone. For a simple core route \(P\) of length \(\ell\), denote by \(h_1,\ldots,h_\ell\in\{1,\ldots,r-1\}\) the gaps between the adjacent core letters being swapped. Define
\[
c_P(a,b)=\min_{\substack{g_1,\ldots,g_\ell\in\{0,\ldots,r\}\\g_i\ne h_i}}\ 
\sum_{i=0}^{\ell}|g_{i+1}-g_i|,\qquad g_0=a,\quad g_{\ell+1}=b.
\]
Then the exact full distance is
\[
 I+\min_{P\ \mathrm{simple}}\left(\ell(P)+\sum_{s=1}^m c_P(a_s,b_s)\right).
\]
An empty core route is included when the endpoints have the same core order. After the single inversion count, the data required are only the \((r+1)^2\) multiplicities of endpoint gap pairs. The formula is a minimum of finitely many linear functions of these multiplicities. For the four-flop square the cost tables have just 25 entries. Thus the spectator count can grow arbitrarily while the route optimization has fixed size.

## Proof

Every legal realization of a fixed core route must clear the swap-gap for each spectator at every core move. A spectator crossing one core mark changes its gap by exactly one, so it must pay at least \(c_P(a_s,b_s)\). Swaps among spectators cost at least their inversion distance independently.

Conversely choose minimizing gap values for each spectator at every swap stage. At each stage make a word with those gap values and any spectator tie order. Moving to that stage with fixed core order can be done by ordinary inversion sorting: it charges exactly the sum of the absolute gap changes as core–spectator swaps, with additional spectator–spectator swaps allowed. At a prescribed core swap the middle gap is empty, so the two core marks are consecutive. This constructs a route with the required number of mixed swaps, but possibly too many spectator–spectator swaps.

To remove the extra swaps, whenever two spectators swap twice, exchange their names at all intermediate states between those two swaps and omit the two swapped edges. The new endpoints of that segment are the old endpoints, and all interior swaps remain legal by independence. The total count of core–spectator swaps is unchanged. Iterating makes every spectator pair swap at most once, hence exactly once for each inversion of the endpoint spectator words and never otherwise. This proves the fixed-route cost even when the spectator endpoint permutations differ.

Finally a loop in the projection to \(\mathcal G\) starts and ends at two full words with the same core order. Replace that segment by ordinary inversion sorting between those words. No core–core pair is inverted, so a shortest unconstrained sort of this segment uses no core–core swap and stays legal. Deleting a loop cannot increase cost. Thus a simple core route suffices, which completes the proof.

[Literal shortest-path replay](https://github.com/eliottcassidy2000/math/blob/3577abe1ebfa3ebb193f37d5e6df1eb795ffd636/03-artifacts/scripts/hadamard_flop_spectator_gap_transport_20261211.mjs) compared 38,980 word pairs with zero to three spectators, including the first opposite-chain interleaving witness of distance 13.
