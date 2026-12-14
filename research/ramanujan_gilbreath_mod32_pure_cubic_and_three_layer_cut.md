# Mod-32 wall certificates: the irreducible three-sign interaction

The [all-layer mod-16 matching](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md) prices every surviving pair. At the next precision there really are three-gate terms that cannot be detected by any single or pair toggle, even in the frozen one-source model.

## Exact path expansion and the new constraint

Take full even source vector 2w in the flat gauge and let P(g), S(g), B(g,h) denote integral Pascal prefix, vector suffix, and intervening bridge. A strictly layered marked chain g_1<…<g_t contributes
```
 2(-2)^t · P(g_1) B(g_1,g_2)···B(g_(t−1),g_t) S(g_t)
```
times the corresponding product of comparison bits. For mod 32, keep t≤3. Expand in flip variables relative to any supplied complete board; top-degree coefficients mod 32 are unchanged (sign changes do not affect a multiple of 16), pair coefficients mod 16 keep their old values up to sign, and single coefficients mod 8 do likewise. A set of recorded bits certifies the read iff it hits every support with a nonzero coefficient after that shift. This follows from uniqueness of the multilinear polynomial on binary inputs by integral inclusion–exclusion, even over Z/32.

First charge every forced one-coordinate gate. In particular, every gate with P odd and S nonzero mod 2 is forced. Among the remaining gates separate senders (odd P and zero S mod 2), receivers (even P and nonzero S), and neutrals (even P and zero S). Every cubic chain starts at a sender and ends at a receiver. If its middle gate has odd P then the middle-to-end pair is already compulsory mod 16. If it has nonzero S mod 2 then the start-to-middle pair is already compulsory mod 16. Thus the only **additional** cubic constraints to check are
```
 sender g → neutral h → receiver k, both Pascal bridges odd.
```
If their endpoints already form a compulsory pair then the cubic constraint is redundant as well, but it is harmless to keep it.

The extra cubic subsystem alone is a minimum vertex cut problem in this three-layer network: capacities on split vertices are their read costs, and all bridge arcs have arbitrarily large capacity. Paths from the source to the sink correspond exactly to the displayed triples. This gives a tractable cubic-only lower bound or an extension after a fixed set of pair reads. It does **not** assert that optimizing all mod-32 pair and triple constraints simultaneously is one min-cut. At still higher precision a chain with a nonneutral interior gate likewise has a compulsory shorter prefix or suffix at lower precision, but two or more neutral positions can reuse the same physical coordinates across levels, invalidating a naive copied-capacity network.

## A pure cubic on a named source

Take distance N=13 and w supported at i=5 with w_5=1. Restrict to the gates g=(3,2), h=(9,2), k=(12,5), with all other marks frozen to zero. The three prefix coefficients are (3,36,792) and the suffix coefficients are (120,4,1). The bridges gh, hk, gk are (1,1,84). Thus each single coefficient after factoring out -4 is 0 mod 8; each pair coefficient after factoring out 8 is 0 mod 4. But the triple coefficient divided by -16 is odd. The mod-32 answers are 14 at all seven settings except 111, where the answer is 30. Exact signed-Pascal propagation gives those eight values directly.

The example is first in distance for this narrowly specified template: one unit named source, three individually free gates, and all other gates flat. The exact search loops N=3,…,13, sources i=0,…,N, and increasing-layer triples. Keep only triples for which all P(g)S(g)≡0 mod 8 and all P(g)B(g,h)S(h)≡0 mod 4. Test the remaining cubic product for oddness. All binomial data are integers; other source weights, more signs, or nonflat reference boards are not covered by the minimum claim.

This is a symbolic frozen cone. The [actual mod-16 pair-census collision](https://github.com/eliottcassidy2000/math/blob/dd69a75a4a4d9cfec05d3b16c17287b765f8174b/research/heraclitus_gilbreath_actual_mod16_collision_preserving_all_row_pair_censuses_20261214.md) motivates looking for genuine prime cubic witnesses next. Neither arbitrary choice of gates on a prime cone nor a prime-wall violation is implied.
