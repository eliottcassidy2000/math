# BSD's local Frobenius-graph overlap: exact Smith layers for several graphs

OpenAI's December 19 manuscript [On the Birch and Swinnerton-Dyer Conjecture for elliptic curves over Q](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=5), Example 1.5, uses joint evaluation along the diagonal and a Frobenius graph to express a local intersection in terms of restrictions. Here is a multi-graph extension with explicit integral precision, in the spirit of our [Newton–Smith overlap ledger](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-pairwise-sliding-newton-smith-ledger.md) and [confluent Ferrers readout](https://github.com/eliottcassidy2000/math/blob/main/research/confluent-ferrers-exact-integral-precision.md). This is an elementary local companion to the manuscript, not an audit of its global rank proof.

## The exact cluster law

Let C/F_p be an elliptic curve, F its p-power Frobenius, and choose m distinct nonnegative indices j. For a geometric base point Y₀ of exact Frobenius period d, group the indices by j mod d. Within each group list them as j₀<⋯<j_(s−1). For joint restrictions to the graphs Y↦(F^jY,Y), the local cokernel of evaluation on this cluster has Smith exponents
```
0, p^(j₀), p^(j₀)+p^(j₁), …, Σ_(i<s−1) p^(j_i).
```
Take the multiset union across the clusters. Modulo the N-th power of the base maximal ideal, the image dimension is Σ_e max(N−e,0) and the loss is Σ_e min(N,e). This exposes more than the pairwise sum: the zero/mod-y row sees only how many graphs meet, not their contact orders.

## Proof

Work after passing to the algebraic closure, and at Y₀ use a formal local parameter y=t(Y−Y₀) with t a parameter at the identity defined over F_p. Translate the fiber coordinate by the common F^jY₀ of the cluster and use x=t(X−F^jY₀). Because t is defined over the prime field and Frobenius respects translation, the cluster graphs are exactly x=y^(p^j). Clusters with distinct fiber points split in the completed semilocal algebra.

Over k[[y]], use Newton polynomials N_i(x)=∏_(h<i)(x−y^(p^(j_h))) to evaluate on the s nodes. They are a basis up to degree s−1; reduction by the monic polynomial of all nodes shows higher powers add no image. The evaluation matrix is lower triangular. Every entry in column i from row i downward has y-valuation Σ_(h<i) p^(j_h), since subtracting two unequal powers of y has valuation the smaller exponent. Dividing that column by its power of y leaves a lower triangular matrix over k[[y]] with unit diagonal. This proves the full Smith list, and base reduction modulo y^N gives the precision statement. The cokernel length is the sum over pairs in the cluster of p^min(j_i,j_k).

For the version with global sections of a line bundle on C, take degree at least m+1. The union of the graph sections over the completed base is a finite flat divisor of degree m; its special fiber has multiplicity s at each cluster point. The special-fiber restriction onto this length-m scheme is surjective because the residual line bundle has positive degree on a genus-one curve and hence no H¹. Nakayama then supplies surjectivity onto the union over the completed base. Consequently its subsequent restrictions to individual graphs have the same local cokernel just computed. This is a single-prime geometric realization of the restriction count, not a claim about lifting the manuscript's selected flags across primes.

## Count the layers over all geometric points

Let M_d be the number of points of exact Frobenius period d, computed by Möbius inversion of #C(F_(p^d)). The aggregate depth-N loss is
```
Σ_d M_d · Σ_(clusters j mod d) Σ_e min(N,e).
```
Only d dividing some positive difference of two chosen indices can contribute. At infinite precision this simplifies to
```
Σ_(i<k) p^min(j_i,j_k) · #C(F_(p^|j_i−j_k|)).
```
This is a local answer to the question of replacing separate pairwise checks by an integral protocol. It also explains why centered Frobenius trace scalars alone are not the same data as intersections at named clusters.

For the manuscript's [Example 16.2](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=889), E_34 at p=5 has 8 points over F₅ and 32 over F₂₅. With graphs j=0,1,2, the eight rational points give exponents (0,1,6). The 24 degree-two geometric points give (0,0,1); no other points contribute to length. The total loss at precision N≥1 is 32+8 min(N,6), hence 40 at precision one and 80 at full precision. The separate pair lengths are 8, 32 and 40, whose sum is 80, but their sum does not expose that six-digit slot.

## Where this fits into the manuscript

In the [Introduction and Part I outline](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=3), the proof toward algebraic rank ≤ analytic rank combines a height comparison on translated, simultaneous flags with an analytic average of weighted prime-power counts. The reverse direction uses Gram tests to select orthogonal translation directions and then needs a separate global argument to realize independent rational points. The local Smith calculation above is a model for the restriction input before any cross-prime gluing. The [marked Paley trace model](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-paley-four-mark-elliptic-trace-separation.md) can sometimes supply the point counts for this local calculation, but cannot supply the global height comparison or rational realization. The manuscript claims rank equality, not the general leading-coefficient formula; this note independently proves only the stated local comparison.
