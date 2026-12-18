# Mixed lie budgets fit in the same dyadic pair bank by reusing empty syndrome cosets

The [one-lie dyadic bipartite code](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8397e5bcf91a81f73f3fc9189314c65b94fe76ce/sources/split-witt-one-lie-dyadic-bipartite-continuation.md) gives each candidate the same allowance. One can handle an exact mixed-budget regime, including singleton candidates, without first spending queries to identify the type of candidate.

Take vertex-disjoint complete bipartite blocks whose two shore sizes are powers of two. Entire blocks are tagged **protected** (allowing up to t future lies) or **safe** (no lies left). Suppose the protected blocks have altogether 2^k candidate edges, and each safe block has at most 2^k edges. Isolated singleton candidates can also be used: represent them as a disjoint star attached to a dummy vertex fixed at parity zero, provided their actual named vertices are not shared with other blocks. Put B_t(q)=sum_(j=0)^t binom(q,j).

If a binary linear [q,k,>=2t+1] code exists, then q fixed legal vertex parity queries suffice whenever
```
E_safe + 2^k B_t(q) <= 2^q.
```
For t=1 this is both necessary and sufficient for every q, including comparison against adaptive parity. Indeed when the inequality holds, the required [q,k,3] code exists by the usual systematic construction with q distinct nonzero columns in q−k rows, since q+1<=2^(q−k). If the protected set consists of stars only this still uses the same budget, not a separate type read.

## Proof: reserve the error cosets, not every word near every candidate independently

Use the dyadic prefix placement to assign protected rectangles to affine coordinate subcubes in F2^k covering its 2^k messages. Encode linearly by the fixed code C. Each protected clean word lies in C, and its possible corrupted words lie in the union of C+e for the error vectors of weights <=t. These are exactly B_t(q) distinct cosets: if two error vectors have the same syndrome their nonzero difference would have weight <=2t in C. Since every word of C is used, the protected report sets together exhaust precisely those cosets and nothing else.

There are 2^(q−k)−B_t(q) untouched cosets, each of size 2^k. Power-of-two safe blocks with size at most 2^k fit into those bins by largest-first dyadic interval packing, because their total size fits. Within a bin give each block a prefix and the remaining bits as the two shore indices. Apply the same linear encoder, then add the bin's coset representative to the first shore's labels. After vertex parity, each edge produces exactly the intended q-bit word. Vertex-disjointness makes these simultaneous assignments legal, including dummy stars (shift every vertex label in a star by its dummy's label so the dummy becomes zero, without altering any edge XOR). Safe words are distinct and lie outside every protected error coset. This proves decoding.

The adaptive lower bound is the weighted transcript count: a protected edge has B_t(q) different padded histories (one per error-location set), and a safe edge has one. Thus the mixed construction meets precisely the same lower bound whenever the indicated linear code exists. If comparing budgets for t>1, optimality follows when smaller q fails that lower bound. No assumption is made that arbitrary block sizes or overlapping candidate vertices can be treated by these cosets.

## Sharp examples and a more general finite packing interface

* Protect eight candidates with one future lie, and add 64 safe candidates in dyadic blocks of size at most eight. A [7,3,3] code reserves eight of the sixteen cosets. The untouched half holds all 64 safe words. Seven checks attain 128 padded transcripts, and six cannot suffice. All candidates use the same bank.
* Protect four with two lies and add 108 safe candidates in dyadic blocks of size at most four. A binary [8,2,>=5] code is spanned by 11111000 and 11000111 (the third nonzero word has weight six). Its 37 error cosets leave 27 cosets of size four, exactly the 108 safe positions. The total 256 fills depth eight; depth seven already needs 224 transcripts and is impossible.
* For several protected budgets, a full code-sized bank can be placed in a different base coset a for each budget j. In the syndrome quotient reserve the translate a+B_j, where B_j is the set of syndromes of errors of weight <=j. Any collection of disjoint translated syndrome balls leaves all other cosets for dyadic safe rectangles. This is an exact finite constructive criterion for this packing architecture, not a claim that volume alone packs arbitrary mixed-radius translates.

Archive lenses: [Erdős #25 multi-tag coset packing](https://github.com/eliottcassidy2000/math/commit/cea28dcaf83bd4e7a94129ac9b5740d5d06eee9a) motivates reserving destination cosets according to their tag; [adaptive mixed Tate counts](https://github.com/eliottcassidy2000/math/commit/d9a1bb06e96023018875a9decd29f1e5560ca30d) motivates charging different residual lie budgets before choosing queries; [the Hamming tensor peeling gap](https://github.com/eliottcassidy2000/math/commit/12f7ff407e2d4e891bdcbc2cde8c814bf1c4481f) distinguishes doing separate local decoders from a single globally reserved syndrome bank. This result concerns disjoint tagged residual blocks, not arbitrary overlapping states of the determinant game.
