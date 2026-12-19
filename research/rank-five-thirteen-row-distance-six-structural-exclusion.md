# A structural proof excluding 13 binary rows of rank five and distance six

2026-12-19. The [exact universal rank-five budgets](https://github.com/eliottcassidy2000/math/blob/b9c235c2a4c17e6207803d59b2f942bb207f34c0/research/weil-rank-five-universal-row-banks-four-to-seven-erasures.md) use an exhaustive binary exclusion of length 13 and distance 6. Here is a short independent proof, connecting the affine-cube row banks to the character spectrum of a five-generator graph. This is ordinary erasure combinatorics.

Assume a binary length-13 dimension-five code C of minimum distance at least six. Any three columns of a generator are independent. Otherwise impose zero on a dependent triple of coordinates, obtaining a shortened length-10 subcode of dimension at least three and distance at least six. The binary residual bound already requires 6+3+2=11 positions. Recall that this bound follows by puncturing on a minimum word of weight δ: it removes one dimension, and every nonzero residual word has a lift with at most floor(δ/2) ones on the punctured positions, so the residual distance is at least ceil(δ/2). Iterate.

Let A be the 13 distinct nonzero generator columns in F₂⁵. There is no odd relation among them. Indeed, a minimal odd relation is a circuit: any proper nonempty dependent subset has even size by minimality, and removing it would give a shorter odd relation. Since rank is five and there are no dependent triples, such a circuit would have size exactly five. Its span H has 16 points. In each of the two cosets of H, A would be an independent set in the Cayley graph with the five circuit vectors as generators. An edge x,y of this graph has x+y equal to a circuit generator z, and all three would be distinct columns, which is forbidden.

**Character bound.** Each character of H gives five signs with product +1, because the sum of the five circuit vectors is zero. The adjacency eigenvalues are therefore 5,1,−3 (and the constant eigenspace is the only eigenvalue 5 since the vectors span). If an independent set has s vertices and indicator f, let f₀=f−(s/16)1. Then

    0 = <f,Adj f> ≥ 5s²/16 − 3(s−s²/16),

so s≤6. The two cosets together could contain at most 12 columns, a contradiction. Thus no odd relation exists.

**Two moments in the affine case.** With no odd relation, assigning value 1 to each generator column defines a linear functional. Its codeword is all ones. Every word other than zero and all ones now has weight 6 or 7 (apply minimum distance to the complement as well); complementation gives 15 of each. The sum over codewords of the number of simultaneously live coordinate pairs is, by these weights,

    15·binom(6,2)+15·binom(7,2)+binom(13,2)=618.

But each of the binom(13,2) pairs comprises independent columns and therefore has both bits equal to one in exactly 2³ codewords. The same count is 624. This contradiction completes the exclusion.

An overall parity bit turns any hypothetical length-12 rank-five code of distance five into a length-13 one of distance at least six. The structural exclusion therefore proves the lower bounds of 13 and 14 installed rows for four and five erasures, respectively. Puncturing a 16-row affine cube attains both simultaneously over all primes as detailed in the linked work; no outside classification is needed.
