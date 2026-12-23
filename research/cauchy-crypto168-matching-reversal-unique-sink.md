# Crypto 000168: matching-reversed cube orientations and exact functional-cycle compiler

Read [README and sinks.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound), including the pair witness t(x)_i=t(y)_i at a differing coordinate and the lexicographic-history proof of acyclicity. Below is an independent exact family; it does not improve the query lower bound.

## Matching reversal theorem

Identify Q_n with subsets of [n]. Orient every edge downward, from the larger set to the smaller. Reverse every edge in an arbitrary matching M of the undirected cube. This always gives a unique sink orientation (USO).

Indeed the target t(x) (x xor its outgoing-direction vector) is 0 at an unmatched vertex, and the unit vector of its matched edge otherwise. For two different vertices x,y the source's USO test asks for a differing coordinate where targets agree. They can disagree on at most two coordinates, so distance ≥3 works. At distance 1 the two targets agree on the edge coordinate because that edge is either reversed for both endpoints or for neither. At distance 2 failure requires both vertices matched to different coordinates inside the two differing directions; these edges would meet at a common intermediate vertex, impossible for a matching. Thus the test holds, including on every face.

## Exact cycle dictionary

Each directed simple cycle must alternate rising and falling edges: consecutive rises are impossible by the matching condition, and the total number of rises and falls must be equal. Thus each cycle stays in adjacent size levels k,k+1. Define the marked graph D_k on matched lower endpoints L of size k, with U_L=L∪{i_L} their mates. Put L→L' iff L'≠L and L'⊂U_L, with |L'|=k. Then every directed simple cycle of length r in D_k lifts to a unique directed cube cycle of length 2r, and conversely, up to cyclic starting point. The intervening down edge cannot itself be reversed because U_L already has its matching mate. Distinct U_L ensure the lifted cycle is simple. Acyclicity is therefore equivalent to all D_k acyclic, an exact small-graph test rather than a heuristic potential.

Every finite functional digraph with no loops and no reciprocal pair can be encoded on level 1: for vertex i take L_i={i} and U_i={i,f(i)}. These are distinct precisely under the stated restrictions. Unmatched sinks are allowed (but omit them from D_1). Each matched lower endpoint leads to its named successor, with the extra ordinary downward exits not creating extra cycles. To handle arbitrary loops or reciprocal pairs, replace every arc by a directed path of length three with private internal nodes; its directed cycles correspond exactly to the original cycles, tripled in length. Thus any finite functional graph has an exact cube-USO cycle representation with cycle lengths multiplied by six. It is not a reduction proving global Collatz convergence: infinite escape is not a finite cycle, and the construction has extra outgoing edges.

## Affine target boundary

If t(x)=Bx+c is affine over F₂, the USO condition is equivalent to all principal submatrices of I+B being nonsingular (restrict the outmap to each face). In particular diag B=0. It is also equivalent to the directed dependency graph j→i when B_ij=1 being acyclic. If it has a directed cycle, a shortest one has neither reciprocal chord nor any directed chord, since any such chord closes a shorter directed cycle; its principal restriction of I+B is singular. Conversely a DAG makes every restriction triangular with unit diagonal. Thus affine USOs are exactly DAGs with arbitrary c; e.g. 25 labeled DAGs on three vertices give 200 affine USOs. Cyclic dependency need not imply a cyclic orientation for nonlinear targets.

## Exact replay

All matchings of cubes dimensions 1–4 enumerated recursively by choosing the least free vertex, leaving it unmatched or pairing it with any free neighbor. Checked the pair test, computed directed cube transitive closure and each D_k closure:
[{"n":1,"count":2,"cyclic":0},{"n":2,"count":7,"cyclic":0},{"n":3,"count":108,"cyclic":2},{"n":4,"count":41025,"cyclic":3692}].

Also exhaustive three-dimensional target-table census (4,096 edge orientations): {"true,true,true,0":200,"true,true,true,1":288,"true,true,false,2":192,"true,true,false,3":48,"false,false,false,3":16}. Keys are (cube acyclic, forced-pair graph acyclic, dependency graph acyclic, number of quadratic target monomials). The forced-pair graph has x→y when every agreeing target bit on differing coordinates agrees with y. This is only a finite census, not an all-size assertion regarding forced-pair reachability.

## Archive and peer crosswalk

* [March 23 tiling perfect matching and self-flip sequence](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e): matching of raw tilings before quotient; here actual cube edges, not complement matching unless distance one, are required for the reversal theorem.
* [March 12 odd-cycle and spectral packing bridge](https://github.com/eliottcassidy2000/math/commit/8b4540c938cc8d70d18acde19ae49eacdd70a334): distinguish individual cycles from their disjoint packing. Our cycle lift preserves vertex-disjoint collections as well as each cycle, since every mate is unique.
* [September 27 Collatz hedgehogs vs functional graphs](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37): exact named-cycle compiler for finite graphs retains periodicity but deliberately has no statement about escape from every finite window.
* Peer [binary forest support topology](https://github.com/eliottcassidy2000/math/commit/3f4781814f35b27a8197c256512cb2701710c203) shows omitted internal states can generate spheres even when the original join tree is acyclic. Our matched lower-endpoint graph likewise distinguishes the intrinsic directed-cycle question from the ambient cube's many undirected cycles.

No improvement of the source query bound, no proof of Collatz or Chan–Pak.
