# The largest number of components in a named tournament deck fiber

The [common named triangle/Hamilton deck fiber](https://github.com/eliottcassidy2000/math/blob/4eb8d1118a4572b533f720a54b743165963ab230/research/tournament-triangle-deck-hamilton-deck-exact-components.md) of an n-vertex tournament can have at most
```
M(n) = max_{0≤r≤floor(n/3)} 2^r r! (r+1)^(n−3r)
```
single-edge flip components. This is sharp, and every maximizing tournament is a transitive sum of r directed triangles and n−3r singletons, for the unique maximizing r. The order of the blocks can be arbitrary.

## Flattening the Gallai tree

For a subtree with L leaves let r count terminal prime nodes, meaning prime nodes with no further prime descendants. These occupy disjoint sets of at least three leaves. Inductively bound its number of components by 2^r r!(r+1)^(L−3r). The formula is one if r=0, in which case the subtree is transitive.

At a transitive node with b nonsingleton children and s singleton children, the local factor is b!(b+1)^s. Each nonsingleton child is strongly connected and contains at least one terminal prime. Thus b≤r, and r!/Π r_i!≥b!, where r_i≥1 are those children's terminal counts. This multinomial inequality follows by exhibiting one word for every permutation of the b blocks of lengths r_i. Replace each child's base r_i+1 by r+1 and pay for the s singleton leaves at the same base. The factors combine to the desired bound.

At a terminal prime node the actual count is 2, and the proposed bound is 2·2^(L−3), with equality precisely when it is a single directed triangle. At a nonterminal prime node the local factor is 2:
- If three or more children contain terminal primes, the multinomial r!/Π r_i! is at least 3!, more than enough.
- If exactly two do, the multinomial is at least 2, and at least one other child supplies a spare leaf that gives strict slack.
- If exactly one does, at least two other children supply spare leaves, paying at least (r+1)² ≥4 for the factor 2.

Thus every nonterminal prime loses strictly. Any equality case has only prime nodes that are literal triangles. In a Gallai tree transitive nodes have strongly connected children or singleton children, so the whole nontrivial tree in the equality case is a transitive root over triangles and singletons (or consists of one triangle). Conversely that flat construction attains the displayed bound for each r.

## Unique split and growth

Write X_r=2^r r!(r+1)^(n−3r). For every admissible adjacent pair
```
X_(r+1)/X_r = [2(r+1)/(r+2)^3] ((r+2)/(r+1))^(n−3r).
```
This is above one iff n exceeds
```
3r + log((r+2)^3/[2(r+1)])/log((r+2)/(r+1)).
```
The threshold strictly increases with r: the numerator log is positive and increasing, and the denominator decreases. There is no equality. If L=n−3r−3≥0, equality would require 2(r+2)^L=(r+1)^(L+2); for L>0 coprimality rules it out, and for L=0 it would say an integer square is 2. Thus the maximizing r is unique and can be located by a monotone cutoff.

The threshold is 2r log r+O(r+log r), giving r∼n/(2 log n). By Stirling,
```
log M(n) = n log n − n log log n − (1+log 2)n + o(n).
```
These are labeled deck components under single arcs. This does not optimize total labeled deck size, require the tournament to be strong, or say Hamilton-path counts themselves are extremal.

## Strong tournaments: the exact price of the root

For n≥3 the maximum component count restricted to strong tournaments is exactly 2M(n−2). The maximum *size* of a strong labeled deck fiber (whether or not its component count is extremal) is 2(n−2)!.

To prove the first assertion, M obeys M(x)M(y)≤M(x+y−1) for x,y≥1. Take optimal r_1,r_2 and singleton counts s_1,s_2 for the two flat formulas. When either r_i=0, monotonicity of M suffices since that factor is 1. Otherwise put r=r_1+r_2 and S=s_1+s_2.
- If S≥1, compare to the term with r triangles and S−1 singletons. Keep one singleton to account for the loss of one leaf, at cost at most max(r_1+1,r_2+1)≤r. Each remaining singleton can use base r+1. The multinomial boost binom(r,r_1)≥r covers the lost singleton.
- If S=0, use r−1 triangles and two singletons. The ratio to the original product is (r/2) binom(r,r_1)≥1.

The Gallai root of a strong tournament is prime and has k≥3 children. Its total component count is at most 2Π_i M(n_i)≤2M(n−k+1)≤2M(n−2). Attainment takes the directed 3-cycle quotient, with two singleton children and an extremal M(n−2) child. The ambient board is strong regardless of the latter child's internal order.

For the size comparison, a general n_i-leaf deck has size at most n_i!: induct on its tree, since each node's local factor is at most the factorial of its number of children and the multinomial coefficient is at least that factorial. Then iterate x!y!≤(x+y−1)! for positive x,y at the strong root. The same 3-cycle wrapper around a transitive (n−2)-vertex child attains the resulting 2(n−2)! bound. The maximizing construction for size need not maximize the number of components.
