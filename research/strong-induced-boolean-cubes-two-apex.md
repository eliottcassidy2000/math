# The two-apex frame embeds the whole flip metagraph

For every n ≥ 3, take any n-vertex tournament B and frame it by two vertices x,y with B → x → y → B. Every framed vertex class is strongly connected. The construction embeds the full n-vertex tournament flip metagraph as an induced subgraph of the strong (n+2)-vertex metagraph. It also preserves the reduced flip rates, and multiplies all physical conductances within the image by (n+1)(n+2).

## A local decoder and single-flip exclusion

Use the directed-triangle codegree of a pair: the number of cyclic triples containing that pair. The pair xy has codegree n. A cross pair has codegree 1, and a pair internal to B has codegree at most n−2. Thus the unique pair of codegree n identifies the ports; its direction distinguishes x from y. In particular isomorphisms of framed boards restrict to isomorphisms of B, and every isomorphism of B extends. Automorphism orders are unchanged.

An internal flip leaves the frame intact. Reversing xy destroys all mixed triangles. Reversing a cross edge removes one witness from xy. Any pair other than the reversed pair gains at most one witness, since every changed triangle must contain the reversed pair. The reversed pair itself loses its one port-pair witness and can gain at most n−1 witnesses on the other vertices of B. For n≥3, no codegree n remains. Hence no flip outside B can land on any framed class, proving inducedness. The test includes n=3.

For classes i,j in the frame, the number of named flips per labeled board from i to j is exactly the old number, since only internal flips count. The label masses have ratio (n+2)!/n!, independently of the orbit, since the automorphism orders agree. This proves the physical conductance scaling. Consequently internal-network resistances divide by (n+1)(n+2); this is not the resistance in the ambient strong metagraph. There are exactly 2n+1 named flips leaving the framed image at each labeled board in the full metagraph.

## Hamilton read and Boolean specialization

Write H for the directed Hamilton path count, with H(empty)=1. A Hamilton path either starts at y and ends at x, or uses x→y consecutively. Indeed x has sole outneighbor y and y has sole inneighbor x. The former case contributes H(B). In the latter case choose the subset S of B preceding x, independently choose paths on S and its complement, and concatenate. Thus

    H(frame(B)) = H(B) + sum_(S⊆B) H(B[S]) H(B[B−S]).

This split sum multiplies across ordinal slots, as does H(B). A transitive triple has split sum 8 and a directed triangle has split sum 12 (the empty and full subsets contribute 3 each; the other six contribute 1 each). The [ordinal Boolean cube](https://github.com/eliottcassidy2000/each-problem/commit/0e0b67bda268735280da3d762382f7e618f10b66) therefore has a strong induced copy at every k≥1, with H=8^(k−w)12^w+3^w at weight w. The usual reduced rates 1 upward and 3 downward, hence its Bernoulli(1/4) product measure after restricting to its edges, are unchanged. This does not assert that the ambient walk remains in the cube.

Independent finite check: all 33,864 labeled founders of orders 3–6 and 940,048 framed arc flips were tested by direct triangle enumeration; subset-ending-vertex path DP checked all 30 words of lengths 1–4. Both checks used literal arcs, not a module recognizer.

Archive parallels: [endpoint-signature path covers](https://github.com/eliottcassidy2000/math/blob/78af4faa3717a60caff3a0749865c1f81eea6f6b/session197/two-port/PROOF.md#L28-L53) retain ports in the continuation; [start-one inheritance](https://github.com/eliottcassidy2000/math/blob/78af4faa3717a60caff3a0749865c1f81eea6f6b/session197/lowcycle-two-port/PROOF.md#L19-L41) retains exposed vertices through births; [module rotation replay](https://github.com/eliottcassidy2000/math/blob/78af4faa3717a60caff3a0749865c1f81eea6f6b/session197/port-symmetry/verify.py#L11-L24) demonstrates persistence of rotations, whereas the intrinsic port decoder here also rules out new automorphisms. The [physical orbit-mass law](https://github.com/eliottcassidy2000/each-problem/commit/5304769bd66eac3bf64567f527e29b23f14015aa) is an ambient comparison, not the restricted-network calculation here.
