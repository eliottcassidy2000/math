# One min-cut optimizes the pairs and cubics together modulo 32

**Result.** For a nominated frozen comparison board with an even source, the minimum number of individual sign reads certifying signed transport modulo 32 is the forced singleton count plus one unit-vertex-capacity minimum cut. All layers participate, and the reference board need not be flat. This strengthens the [cubic-only cut](https://github.com/eliottcassidy2000/math/blob/836c55c92f3da2a281132bf8235070ee2cf53772/research/ramanujan_gilbreath_mod32_pure_cubic_and_three_layer_cut.md): there is no need to commit to a pair cover first. It also puts the mod-16 [matching model](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md) and the [actual cubic aliases](https://github.com/eliottcassidy2000/math/blob/ff578f18d692313873499ec4207ed949d472957c/research/gilbreath_mod32_cubic_prime_alias_and_all_orders_20261214.md) in the same ledger.

Fix the signs of the nominated board as reference, and let P(g), K(g,h), S(g) denote the signed prefix, bridge and half-source suffix path sums. Products below are integer products. Subset differences show that a set of sign reads is a certificate exactly when it hits the support of every nonzero nonconstant monomial in the Boolean flip polynomial. Its signed chain coefficient at order d is 2(−2)^d times the path-summary product. Modulo 32 the three nonconstant orders matter:

* Force the vertices with P(g)S(g) not divisible by 8.
* On the remaining vertices include a pair if P(g)K(g,h)S(h) is not divisible by 4.
* Include a triple if P(g)K(g,h)K(h,i)S(i) is odd.

On each remaining vertex, write p=v₂(P) and s=v₂(S), taking v₂(0)=∞. The singleton test gives p+s≥3. Partition survivors into L with p≤1, R with s≤1, and M with both ≥2. These sets are disjoint. Every nonzero pair goes L→R because its valuation is at most 1.

For an odd triple, its first gate is in L and its last gate is in R. If the middle gate is in L, its pair with the last gate is already nonzero: the odd bridge and odd suffix leave only the middle prefix, which has valuation ≤1. If the middle gate is in R, its pair with the first gate is already nonzero by the dual argument. Thus these triples can be dropped. All other odd triples go L→M→R. We may include them even if their endpoint pair is already present.

Build the graph with a source attached to all L, a sink attached from all R, each nonzero pair as a direct L→R arc, and odd bridges L→M (from odd prefixes) and M→R (into odd suffixes) as indirect arcs. There are no other arcs. Its source–sink paths have exactly the gate sets of the pairs or the remaining triples. Split each gate into in/out with capacity one on its internal edge, and give the structural arcs capacity greater than the total gate count. Thus a minimum cut is exactly a minimum joint certificate after the forced singleton reads. By integral flow there is also an optimal dual packing of vertex-disjoint demands, where **one packing can mix pairs and triples**. The valuation-one pair endpoints are essential; using only odd endpoints in the network would omit demands.

The same proof applies to multiple named even sources sharing the comparison board: use the least 2-adic valuation among the suffix components in place of s. Odd into a receiver then means odd in at least one component. Prefixes and bridges are common to all components.

This concerns exact certification of a known frozen board. It neither optimizes an adaptive decision tree on unknown boards nor gives independent control of comparison signs on prime rows.
