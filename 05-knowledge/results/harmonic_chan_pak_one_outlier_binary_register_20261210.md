# A one-outlier tournament supports a repeatable 2H+1 child

December 10, 2026. The [single-reversed-seam model](harmonic_chan_pak_single_reverse_seam_near_doubling_20261210.md) can realize 2H−1 but cannot give a nontrivial plus child. **Two reversals sharing the outlier are enough to realize a closed 2H+1 chain.** The fully marked one-outlier model has a two-integer binary register, and sampling that register gives a product law relating the natural and reversed digit orders.

Let the backbone be a transitive ordered list of a vertices 1,…,a. Add one vertex b which beats all backbone vertices except a chosen set S. Thus i→b exactly for i∈S. Let H_a(S) be the spanning path count. Whenever b is internal, the vertices before b form an increasing subset whose maximum is some i∈S, and the complementary increasing subset after b must not begin at a member of S. If b is terminal the same rule allows an empty complement. It follows exactly that
    H_a(S) = 1_(1 notin S) + sum_(i∈S) [
                 2^(i−1) − sum_(j∈S, j<i) 2^(i−j−1) − 1_(i+1∈S) ].
For each predecessor i, vertices above i must follow b and those below are optional. If an earlier marked j is first in the complement, all vertices before j are in the prefix and those strictly between j and i are optional, costing 2^(i−j−1). If every vertex below i is included, the first complement is i+1 unless it is empty, costing one exactly when i+1 is marked. If the prefix is empty, the outlier can start precisely when it beats backbone vertex 1.

## Two plus chains, contrasting the single seam

Take S={p,q}, 2≤p<q, and add a new first backbone vertex which is beaten by b. The marked positions both increase by one. If q−p is 1 or 2, the exact formula gives H_new=2H+1, with
    H=3·2^(p−1)−1   when q=p+1,
    H=5·2^(p−1)−1   when q=p+2.
The gap is unchanged, so the plus rule can be repeated indefinitely. In particular this gives 5→11→23→47→⋯ and 9→19→39→79→⋯ in a fixed structural family, whereas a single mark p≥2 gives H=2^(p−1)+1 and repeated 2H−1. This provides both operations on particular closed families, not both children from every parent.

## Binary register and digit reversal

Normalize the first backbone bit to 0, writing b_i=1_(i∈S). A marked initial vertex otherwise acts as an ordinary source and can be stripped off. Begin after the first 0 with (G,H,last)=(2,1,0). Appending a bit z∈{0,1} at the tail gives the exact update
    (G,H,last) ↦ (2G−z, H+z(G−last), z).
In particular a zero extends the backbone while preserving H. The formula follows by storing G=2^(i−1)−sum_(j<i) b_j 2^(i−j−1) just before the next index i.

For a word of length a let N=sum_i b_i 2^(i−1) and R=sum_i b_i 2^(−i), its reversed binary fraction. Then the pair correction is
    sum_(j<i) b_i b_j 2^(i−j−1)
      = sum_j b_j floor(N/2^j)=NR+O(a).
The adjacent correction is O(a) too, so H=N(1−R)+O(a), uniformly in the word. Take b₁=0 and b_a=1 with the intervening bits iid fair. Then N/2^a and 1−R converge jointly to *independent* uniform [1/2,1] variables: their first any fixed number of significant bits come from disjoint ends of the word. Thus H/2^a tends to their product, of density
    4 log(4x)       for 1/4<x≤1/2,
    4 log(1/x)      for 1/2≤x<1.
This describes multiplicity-weighted path-count locations in the finite word family; it is not an estimate of the number of distinct attainable integers. It gives a compact arithmetic model with a controllable plus branch, but no proof that the model or any fixed-width grammar covers the Chan–Pak targets.
