# Two boundary states suffice for the full one-prime fractional layer price

This compresses the [exact residue-trie dynamic program](https://github.com/eliottcassidy2000/math/blob/1788aa5f87fe227af7ce52cdd3f8b9e736298192/research/absolute-shtuka-projective-layer-prime-trie-exact-height-dp.md). Whether or not the [nearest-cluster saturation test](https://github.com/eliottcassidy2000/math/blob/5ca6f83ca323d678c2216b8e3db7ecdbb6d94960/research/absolute-shtuka-fractional-layer-nearest-cluster-criterion.md) passes, the exact fractional value and a realizing layer law are obtainable with **two states at each node**, using linear arithmetic work after the marked trie is built. For ordinary matching the analogous exchange gives the known one-stub carry.

## Cut replacement

On distinct integers x_i let the edge weight be v_p(x_i−x_j). Each coordinate has incident missing-pair probability 2/n. Scale edge probabilities by n. The degree is now two, and an optimum can be chosen integral: the degree-one fractional matching polytope has half-integral extreme points (isolated weight-one edges and odd half-weight cycles). Equivalently use loopless degree-two multigraphs, allowing a doubled edge. Divide the final integer objective by n.

Compress the residue trie and refine any multifurcation to a binary comb at its original depth. On each edge between leaves, use the original valuation as the primary weight and the combinatorial depth of its binary-trie least common ancestor as a secondary lexicographic weight. Along any rooted path these depth labels increase strictly in lexicographic order. Choosing an optimum for the secondary objective among primary optima therefore does not change the requested price.

Consider any proper subtree C. If at least three multigraph edges cross its cut, two of those edges have four distinct endpoints (a,b),(a',b'), with a,a' inside. Indeed a pairwise-intersecting bipartite multiset of edges has a common endpoint, which could have degree at most two. Replace these two edges by (a,a') and (b,b'), allowing a doubled edge if one was already present. The inside edge weighs strictly more in lexicographic order than the larger crossing weight, since its least common ancestor is below both outside ancestors. The outside edge weighs at least the smaller crossing weight by the least-common-ancestor ultrametric inequality applied to b,a,b'. Thus the replacement strictly improves the lexicographic total, a contradiction. Every cut crosses with at most two edges. Its crossing number is even by the degree-two handshake identity, so the only states are zero and two. The same proof for degree one permits at most one crossing edge, with parity prescribed by the subtree size.

## Constant work per join

Use states F₀ and F₂ for the greatest primary total earned inside the subtree, with zero and two unmatched stubs respectively. A leaf is (−∞,0). At a binary join at original valuation h, let L and R be the two child state pairs. The exact recurrence is
```
F₀ = max(L₀+R₀, L₂+R₂+2h)
F₂ = max(L₂+R₀, L₀+R₂, L₂+R₂+h).
```
All interchild edges have weight h. If both children expose two stubs, we can join both pairs and close the cut, or join one pair and pass two stubs upward. Stubs may be at the same leaf; using two in one join is simply a doubled edge if both partner stubs also coincide. Backtracking recovers a valid multigraph, so the original objective is the root F₀/n. The cut exchange proves there is no loss from restricting to these states, even on binary joins inserted artificially at equal valuation. The rooted tree has O(n) nodes after unary compression and binary refinement. The arithmetic cost after construction is therefore O(n), and the original column labels are retained in the output.

For p=2 and x=(1,5,11,17,4,6), the integer score is 12, as in the full trie computation; the inconsistent sum of individually optimized depths is 13. For x=(0,4,2,1) at p=2, the score is 4, so the fractional mean is 1, not the vertexwise bound 5/4. I compared the two-state recurrence with unrestricted exact degree-two multigraph enumeration for 1,600 examples (p=2,3,5,7; n=2 through 9; 50 distinct integer lists at each size and prime). All matched. This optimization is for one prime and does not construct a shared global arithmetic layer law.
