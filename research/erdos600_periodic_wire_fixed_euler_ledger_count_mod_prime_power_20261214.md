# Counting the words in a fixed periodic-wire ledger

The [periodic-wire Euler decoder](https://github.com/eliottcassidy2000/math/blob/f96cca1dd52a48ba7f7f0be992a2f8ad2f707e98/research/erdos600_exact_score_periodic_wires_euler_transition_counts_20261214.md) finds a connected transition ledger for an exact score. Once a ledger and its endpoints are fixed, it can also count its literal sign words modulo any fixed prime power, with no expansion of the binary-encoded length. This is the ordered-wire counterpart of the fixed-pool conditioning in [Littlewood's forest-grammar ledger read](https://github.com/eliottcassidy2000/math/blob/bd26e39ed8b4abb1cee93584820f2c9e1303ee88/research/erdos600_forest_grammar_ledger_marked_exact_probabilities_20261214.md). The connected-path condition contributes a determinant, not just a product of multinomials.

## Last exits and identical transitions

Let n_uv be the transition multiplicity from phase-sign state u to v, let d⁺(u)=Σ_v n_uv, and fix initial and terminal states s,t, possibly equal. Restrict to the occupied states. Under the degree and connectivity conditions, the literal number of words with this ledger is
```
τ_t · [ ∏_u (d⁺(u)−1+1_{u=t})! ] / [ ∏_(u,v) n_uv! ] ,
```
where τ_t is the number of spanning arborescences toward t in the directed multigraph with *labeled* parallel edges. It is a cofactor of the out-Laplacian with loops canceled. For a zero-length path the count is simply one when its two named states agree, otherwise zero.

This is the [classical last-exit theorem](https://pure.tue.nl/ws/files/3311129/597493.pdf) adapted to indexed sign words. Temporarily distinguish the edges. The last departure from every u≠t gives a directed tree toward t: last-departure times strictly advance until t. Conversely, reserve those labeled tree edges as the last outgoing edge at each nonterminal state and order all other outgoing edges arbitrarily. Follow each local list from its front, starting at s. It cannot stop early at a nonterminal by the degree balances. If it stops early at t, the unused edges are balanced, and any state with an unused edge has its last-exit edge unused. Following those tree edges would force an unused outgoing edge at t, a contradiction. Hence each chosen tree and local list gives a labeled trail. The local order factors are the numerator factorials. In a literal indexed word the copies of an identical arc are interchangeable; every word has exactly ∏ n_uv! distinct labelings of those copies. Starting at a fixed state rather than dividing by cyclic rotations also handles the closed wire.

## Modulo prime powers without constructing factorials

For modulus ℓ^a, first compute τ_t as an exact determinant of size at most the state count. Its bit length is polynomial in the compact ledger. The ℓ-adic valuation of each factorial follows by repeatedly dividing its argument by ℓ. The factorial unit satisfies
```
U(n) = (product of 1≤u≤n with ℓ∤u) · U(floor(n/ℓ))  mod ℓ^a .
```
The displayed partial product splits into full blocks of length ℓ^a and one prefix. Precompute a block and use modular exponentiation. After canceling the valuations, return zero if the remaining valuation is at least a, and otherwise multiply the remaining power of ℓ by the ratio of units (only units are inverted). This is polynomial in the bit lengths of the multiplicities with dependence on the number of states and ℓ^a in the prefactor. It also provides a compact exact determinant/factorial expression when the expanded answer is too long to print.

For example, a centered walk with r excursions of one specified type and s of another has binomial(r+s,r) indexed words. At r=2^1000 and s=3·2^1000 the valuation is exactly two, so the count is 4 mod 8. A ledger can therefore preserve a nonzero residue even with an astronomical length.

[Exact replay](./erdos600_periodic_wire_fixed_euler_ledger_count_replay_20261214.js): 6,177 ledgers and endpoint pairs on one through three states, lengths one through eight, agree with literal word enumeration. This counts a **single fixed ledger**. It does not sum over all ledgers on an exact balance/score slice, nor settle any graph extremal gap.
