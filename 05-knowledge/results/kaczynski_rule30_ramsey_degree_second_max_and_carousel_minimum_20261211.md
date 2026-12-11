# The second-largest finite Ramsey degree in the two-wing age, and an infinite degree-two rail

2026-12-11. Consequences of [Gauss's exact bare-age degree formula](gauss_rule30_bare_age_exact_ramsey_degrees_20261211.md). These concern finite copy-coloring degrees, not infinite big Ramsey degrees.

Let L(T) be the number of labelled partitions of T into two transitive wings (empty wings allowed). The degree is L(T)/|Aut(T)|. A transitive n-board has degree 2^n. For every n≥4, the largest degree among **nontransitive** n-vertex boards in this age is

    5·2^(n−3).

Equality holds exactly for an ordinal sum of one strongly connected four-vertex tournament and singleton vertices. At n=3 the only nontransitive case is the directed triangle, of degree 2.

## Why the second maximum is rigid

A labelling works exactly when every directed triangle is bichromatic, because a tournament with no directed triangle is transitive. Under iid fair vertex bits, any triangle is monochromatic with probability 1/4. If T has exactly one directed triangle, every outside vertex must point uniformly to or from it: a nonuniform cut of a strongly connected triangle contains a traversing edge in the direction that creates a new triangle through that outside vertex. The outside vertices themselves are transitive, and their orientation relative to the triangle places the triangle at one cut in their order (any inversion creates another triangle). Thus |Aut(T)|=3 and its degree is (3/4)2^n/3=2^(n−2).

If T has at least two distinct directed triangles, the probability both are monochromatic is at most 1/8. It is 1/8 for triangles sharing two vertices (all four involved bits must agree), and 1/16 if they share one or are disjoint. Hence L(T)≤(5/8)2^n. Equality forces a shared edge and no further triangle. To justify the last assertion, let H be the union of the two triangles that share an edge and suppose a third triangle C exists. Color C all zero. Neither of the first two is contained in C because all have size three and are distinct. If their shared edge is entirely zero, give each of their remaining available vertices a one (if neither had such an available vertex it would be contained in C). If one endpoint of the shared edge is already zero and the other is not in C, set the latter to one; then both earlier triangles are automatically bichromatic. If neither endpoint is in C, assign them opposite bits. This exhibits at least one further excluded coloring. If the shared edge is entirely in C, setting the remaining available vertices to one is always consistent. Therefore any third triangle lowers the labelled count strictly.

When the two triangles share an edge and are all the triangles, their union is a strongly connected four-vertex board. Every outside vertex treats each triangle uniformly as above, hence treats their union uniformly because they intersect. The outside order places this unique strong block at one cut. The strong four-board has trivial automorphisms: a nontrivial automorphism on four vertices of a tournament would have a 3-cycle orbit (an involution cannot preserve an arc); the fourth vertex would then see that orbit uniformly, contradicting strong connectivity. The whole ordinal sum also has trivial automorphisms. The labelled count of 10 on the block, times 2 per remaining singleton, therefore attains the claimed degree, and the equality classification follows.

More generally the degrees multiply under ordinal sums of nonempty boards. Each chosen wing is transitive if and only if its restriction to every block is, so labelled-split counts multiply. Automorphisms of a tournament preserve its ordered strong components, hence cannot mix the summand intervals and their group orders multiply.

## Infinite minimal degree among odd orders

On Z/(2k+1) let i point to i+1,…,i+k. In any transitive set the source forces every other element into its forward k-neighborhood. Hence a transitive split has wing sizes k+1 and k, and the larger wing must be a complete consecutive (k+1)-block. Conversely such a block and its complementary consecutive k-block are transitive. There are 2(2k+1) labelled choices. The cyclic rotations are all automorphisms: a permutation fixing 0 fixes its in- and out-neighborhoods pointwise, since both induce linear tournaments and have no nontrivial automorphism. Thus the degree is 2 for every k≥1. This is an explicit infinite rail of minimally ambiguous boards even though their world has exponentially many Ramsey expansion labels in the transitive examples.
