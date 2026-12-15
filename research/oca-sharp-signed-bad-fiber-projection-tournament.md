# The exact signed projection cost in Gu's partial-word graph

[Qiyuan (Alex) Gu’s OCA manuscript, §2, Lemma 2.2](https://github.com/FireflySentinel/open-coloring-axiom/blob/main/paper/oca.pdf) projects a closed independent set using two cross-adjacent basic boxes. The boxes are a useful finite comparison test in their own right. In the product of binary partial-word incompatibility graphs, the exact number of projected independent classes has a **sign factor 2^(d−1)** that a coordinate-only reading misses. This proves a finite quotient statement and the local countable version, not a new verification of the forcing theorem.

## The universal bad-fiber graph

For a simple graph H define A(H) to have an unordered edge of H as its vertex. Join edges e,e′ in A(H) if **there is no** H edge between any endpoint of e and any endpoint of e′. For graphs G,H use the categorical product: (x,y) adjacent to (x′,y′) iff both coordinates are adjacent. If F is independent in G×H, let D be the set of vertices x whose fiber F_x contains an H edge. Choose one such edge e_x for each x∈D. Then x↦e_x is a graph homomorphism G[D]→A(H), since any cross H edge would contradict independence of F. Conversely take G=A(H) and F={(e,y):y∈e}; then F is independent and every base vertex is bad. Thus χ(A(H)) is the best possible universal coloring budget for the bad projection. This argument retains an actual **pair** in each bad fiber instead of only asking whether a fiber is nonempty.

## Binary partial words: sharp coordinate and phase count

For each block i=1,…,d, take words on n_i sites with letters 0,1,* and join two words precisely when they conflict at a site, with 0 versus 1. Let H be the categorical product of the d block graphs. Assume every n_i≥1. Then

    χ(A(H)) = ω(A(H)) = 2^(d−1) ∏_i n_i.

**Upper bound.** For an H edge choose one conflicting site in each block. Order its two endpoints so the first selected site has sign 0→1. Record the d selected sites and the remaining d−1 signs. Two H edges with the same report cannot be adjacent in A(H): the first endpoint of one conflicts with the second endpoint of the other at **all** selected sites, yielding a cross H edge. Thus each report gives one independent class.

**Sharpness.** For every such report construct an edge whose endpoints specify only those selected sites, with the recorded opposite signs, leaving all other sites *. Take any two different reports. If a site differs between their tuples then no cross pair conflicts in that block, by unspecified entries. If sites agree but the normalized signs differ, each possible cross pair agrees in at least one block: same-role pairs agree in the first block, different-role pairs agree in a block with a changed sign. Again no cross H edge exists. These edges form the required clique in A(H), giving simultaneous sharpness of the projection coloring and clique bound. In particular for d=3 the coordinate tuple has four genuinely distinct relative sign states; flipping both endpoints is a gauge, but independent flips of individual blocks are not.

A direct tournament consequence: if G is the underlying graph of a tournament, then every two base vertices are adjacent, so the number of bad fibers of an independent F is at most this same integer, and equality is attainable using the clique construction. This bounds troublesome fiber **vertices**, not the number of arrows needed to reconstruct a tournament order. It is complementary to [Ramanujan's oriented ternary-word comparison](https://github.com/eliottcassidy2000/math/blob/8a07927467321450a0e3a9f541a8fef8837730e3/research/oca-oriented-ternary-words-and-tournament-order.md), which asks a different oriented covering question.

## Closed sets and the fixed-name point

For countable sites per block, take the product topology with * a third symbol. Each report is represented by two compact clopen boxes giving cross adjacency. If the original F is closed in X×H, the sets of base points whose fibers meet either box are closed: a compact vertical box makes projection of a closed set closed. Their intersection is one closed independent set, exactly the two-box geometry in Gu’s lemma. Countably many reports cover the bad projection, and already one countably infinite block gives a countable clique of distinct reports, so a finite uniform bound is impossible there.

The forcing part of Gu’s manuscript uses considerably more: Proposition 8.1 reflects a graph name to a smaller family of names, and Proposition 7.1 extends avoidance to colorings using outside coordinates **without changing the chosen vertex name**. The construction below uses neither of these forcing results as a hypothesis; the analogy is to keep the pair of marked extensions and their common base, not to infer a forcing theorem for tournaments, primes or the arithmetic source. A direct formal transfer to a proposed Gilbreath rail family would require proving its joint bad relation is independent in the relevant product graph; the projection count alone gives no gap or apex estimate.

## Three archived parallels

- [The ternary Erdős #151 plane](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/gauss_erdos151_ternary_plane_partial_bijection_private_defect_20261212.md) carries a partial transport of words rather than a count. A bad fiber here also needs its two actual boundary words.
- [Rectangular tournament cut panels](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/five_site_fermat_lifts_20261203/CUTS.md) retain more than cut entropy. Here a site tuple without signs identifies distinct members of a sharp clique.
- [Fruit Smith tetrahedron](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/fruit_tetrahedron_smith_20261206/TETRAHEDRON.md) distinguishes a fourth retained return coordinate from the three visible positive arms. Here the finite four-state sign register arises from independent roles modulo their common flip, not from an identification with that elliptic curve.
