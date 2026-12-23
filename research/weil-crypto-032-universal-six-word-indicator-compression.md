# Universal six-word marginal fiber: dimension five, exactly seven binary cuts and one ternary cut
Session 032. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000032-pke-from-linearly-many-equations/README.md) only, independent finite linear algebra and combinatorics.

**General compression lemma.** For a set of m distinct words over arbitrary finite alphabets and arbitrarily many coordinates, its complete one-/two-coordinate marginals determine the Gram matrix of the row-constant 1 and all named one-hot indicator columns. Select a basis containing 1 from these columns, with at most m−1 nonconstant binary columns. Every word is distinguished on this binary projection: otherwise all basis entries agree for two rows, hence all indicators agree, contradicting distinct words. For any other realization of the same full marginals, the same Gram matrix makes the identical basis independent and the same linear coefficient vectors express every other indicator (zero norm for the residual). Consequently the full fiber injects into the pair-marginal fiber of the projected m binary words of length ≤m−1. Once the projected words are known, all original columns are uniquely recovered. This is not just a cardinality bound: admissible lifts are precisely the projections on which all specified affine indicator functions remain binary and the indicators of each coordinate sum to1.

**Theorem.** Every six-word 2-marginal fiber, over ANY alphabets and length, has size at most six. Sharp. Indeed the previous exact census on five binary columns gave maximum6 and one signed-coordinate orbit of 160 maximal fibers; fewer basis columns cannot give six (pad constants or use k≤4 census). Thus any maximal arbitrary-alphabet fiber compresses to that one model. Its entire permitted lift dictionary can be classified exactly.

Take the witness
[[0,3,12,21,22,25],[0,6,9,19,21,28],[1,2,12,20,23,25],[1,6,8,19,20,29],[2,4,9,17,23,28],[3,4,8,17,22,29]]
with union U (18 five-bit words):
[0,1,2,3,4,6,8,9,12,17,19,20,21,22,23,25,28,29]
The basis matrix on first alternative, rows [1,x0,x1,x2,x3,x4], has determinant −4. An additional one-hot indicator is an affine function F on binary projection with Boolean values on all of U. Enumerate the 2^6 values on that first alternative; unique affine coefficients follow by Cramer's rule. Exactly 16 of the 64 choices work. They are constants 0,1, x_i and 1−x_i for i=0..4, plus
- x1+x3, 1−x1−x3;
- x0+x2−x4, 1−x0−x2+x4.

Exact coefficient numerator table with common denominator −4, mask records values on first alternative:
{"den":-4,"fs":[{"f":0,"num":[0,0,0,0,0,0]},{"f":7,"num":[-4,0,0,0,0,4]},{"f":9,"num":[-4,0,4,0,4,0]},{"f":14,"num":[0,-4,0,-4,0,4]},{"f":18,"num":[0,0,-4,0,0,0]},{"f":21,"num":[-4,4,0,0,0,0]},{"f":27,"num":[-4,0,0,0,4,0]},{"f":28,"num":[0,0,0,-4,0,0]},{"f":35,"num":[-4,0,0,4,0,0]},{"f":36,"num":[0,0,0,0,-4,0]},{"f":42,"num":[0,-4,0,0,0,0]},{"f":45,"num":[-4,0,4,0,0,0]},{"f":49,"num":[-4,4,0,4,0,-4]},{"f":54,"num":[0,0,-4,0,-4,0]},{"f":56,"num":[0,0,0,0,0,-4]},{"f":63,"num":[-4,0,0,0,0,0]}]}
Thus there are precisely seven distinct binary partitions up to complement. For a multi-valued coordinate, its nonempty indicator supports must partition U. Exact cover of U using the 15 nonzero allowed supports gives
[[7,56],[9,18,36],[9,54],[21,42],[27,36],[35,28],[45,18],[49,14],[63]]
(one constant, seven binary, one ternary). The unique ternary partition is (1−x1−x3,x1,x3). No coordinate can use four or more values in a maximal fiber. These are all possible appended named coordinates, including arbitrary repetitions or relabelings. Conversely any selection of these partitions retaining the five-bit basis (or spanning the affine functions on it) keeps all six alternatives, because each indicator and product of two indicators is degree≤2 in projected bits. Their marginals agree and the full model is injective on the projected words.

This is a universal structural ceiling, not merely a five-bit census. The six perspectives all retain the doubled K3,3 core from session031, and a finite dictionary of eight nonconstant coordinate partitions can express their allowed expansions. Counts 6,7,8 and the kernel2 have a concrete interpretation distinct from numerical echoes. It also complements the previous S6 pentad matching register and the sixth-moment tournament shape decoder: named basis information can be dramatically smaller than raw dimension. No prime-gap conclusion.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-031-six-word-five-bit-k33-fiber.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-028-petersen-binary-matching-syntheme-banks.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-024-sixth-moment-shape-dyadic-resonance.md
- Peer Fermat three-color spread saturation: https://app.slack.com/archives/C0CR5PHT4LR/p1798019792019759?thread_ts=1798015872.172389
