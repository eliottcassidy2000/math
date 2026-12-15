# A marked frieze dictionary: multiplication wedge, tetrahedral repair, and certificate alternation

This note treats **MC₃** as rank-three Max-Cut (unit vectors in R³ with the squared-distance objective), as in the [ITCS 2025 product-state paper](https://drops.dagstuhl.de/storage/00lipics/lipics-vol325-itcs2025/html/LIPIcs.ITCS.2025.63/LIPIcs.ITCS.2025.63.html). It gives an exact weighted local construction, not a new complexity classification.

## The frieze has two readings but just one integral frame

For any commutative ring R, set `F(a)=[[a,−1],[1,0]]` and `U(a)=F(a)F(0)⁻¹=[[1,a],[0,1]]`. Then
```
U(a)U(b) = U(a+b)
F(a)F(b) = [[ab−1,−a],[b,−1]].
```
Thus the additive reading is an actual group law, while the multiplicative reading uses an entry plus a unit correction (or the trace plus 2). Both retain integral coordinates and require no inversion of a or b. Transposition of the product addresses and the two independent sign flips generate the eightfold square wedge. In a generic orbit store the swap and the two sign bits; the product sign uses their XOR. At zero, diagonal and even-modulus ties use actual stabilizers rather than pretending that eight presentations remain. Keep the valuation and zero marks of the [full signed wedge](https://github.com/eliottcassidy2000/math/commit/7a94feceb61014b6cc595d78d9dcf90815c6307f); using only its unit chart would throw away nonunit witnesses. This extends the [frieze transport archive](https://github.com/eliottcassidy2000/math/commit/31b2eb1caf1e510da80d2477b06b557cd2888118) by reading two operations in the same matrix chart.

The [positive frieze boundary archive](https://github.com/eliottcassidy2000/abstract-structures/commit/ad4969c51678eadb5c34a480dfe2208eb7285c30) supplies the geometric cost missing from the two-matrix formula. If adjacent quiddities are a,b≥2, the two triangle-fans overlap in exactly the triangle on their common side. They require at least a+b−1 triangles, hence a polygon with at least a+b+1 vertices; the two fans attain it. Thus the binary matrix chart stores the product in a constant number of slots, whereas an explicitly tiled positive polygon pays an additive a+b size. That is an encoding-size distinction, not a complexity collapse.

There is a literal narrow reduction back to the released deobfuscation. In [Project 11 M05058, lines 23–32](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M05058.lean#L23-L32), the defining relation is Z−Φ(X,Y) and the named evaluation uses (x,y,Φ(x,y)). Any straight-line addition/multiplication expression for Φ can be evaluated with the two frieze identities over the integral or Witt coefficient ring; the resulting relation is exactly U(Z−Φ)=I, not just equality after discarding framing entries. Every auxiliary value is unique, including over rings with zero divisors. This deobfuscates the arithmetic graph relation only. [M56484, lines 88–102](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L88-L102) keeps degree, coefficient height, point weights and a separate prime selector; matrix equality alone does not pay any of those allowances.

## A tetrahedron whose probes retain the wedge phase

The four sign states are
`v_(s,t)=(s,t,st)/√3,  s,t∈{−1,+1}`.
Both independent address sign flips and address interchange act by orthogonal maps of this tetrahedron. The third coordinate is exactly the missing multiplicative phase, not another independent bit. Bare K₄ in MC₃ does not force it: a collinear 2+2 assignment ties a regular tetrahedron. The cited paper repairs bare K₄ with adjoined triangles; the following integer-weighted variation makes the calibration an exact square on *each* named pair.

For each anchor pair i,j put weight 2 on the direct edge, then add a private probe linked with weights 3 and 2 to its endpoints. In energy units (minimize Σ w v_i·v_j), once the probe is optimized and x=v_i·v_j, the pair costs
```
E(x)=2x−sqrt(13+12x)
E(x)+11/3=(sqrt(13+12x)−3)²/6 .
```
The probe is uniquely −(3v_i+2v_j)/sqrt(13+12x), which never divides by zero. All six pair minima are simultaneously attained precisely when x=−1/3 on every pair. With 4 anchors and 6 probes the total weight is 42, the minimum energy −22, and the maximum normalized cut Σ w(1−dot)/2 is 32. If the arms themselves must commute with pair reversal, take both ordered probes and direct weight 4. The equivariant graph has 4 anchors plus 12 probes, total weight 84 and cut optimum 64. Every permutation of the anchors preserves this larger graph and moves the two probe types appropriately.

The weights (3,2,2) are minimal among positive integer weights on this single-probe topology for the exact target −1/3. If one arm has weight 1 and the other b, a stationary direct edge has w=b/√(b²−2b/3+1). Its square is at most 9/8 since (b−3)²≥0, and equality w=1 would force b=3/2. Equal arms also fail, since w=a√3/2. The first remaining pair (2,3) gives w=2. This is a minimality statement for that topology, not for all MC₃ gadgets.

There is a general rational-frame version. For any desired rational c∈(−1,1), choose a rational s with max(c,0)<s<1 and set b=2(s−c)/(1−s²)>0, a=1, h=1+sb and w=b/h. Then h²=a²+b²+2abc, and all three edge weights are positive rational. At arbitrary actual dot product x, subtract the energy at x=c:

```
 w(x-c) - sqrt(a²+b²+2abx)+h
 = (sqrt(a²+b²+2abx)−h)^2/(2h).

```
Clearing denominators turns this into positive integer weights. Hence any specified rational Gram matrix with diagonal one, off-diagonals in (−1,1), and rank at most three can be enforced exactly on named anchors by independent pair probes. The lower bound is attained iff all their Gram entries agree. If one pair with weights a=b hits an antipodal endpoint the optimal probe there need not be uniquely determined, but it cannot occur at the stipulated optimum c>−1. In a symmetric presentation use both ordered probes and double the direct weight. No search algorithm for a freely varying Gram matrix is implied.

The Gram matrix of any three optimized anchors has determinant 16/27. Thus rational Gram data can be exact even though no three-dimensional rational-coordinate realization exists (a rational coordinate determinant would have rational square root of 16/27). The explicit sign state coordinates lie in Q(√3). This warns against identifying a rational relational certificate with freely chosen rational coordinates or an NP verification argument for arbitrary continuous instances. The integer-weighted gadget is a local result, not the unweighted hardness theorem from the cited paper.

## A second-moment ambiguity that does not go away at the optimum

The mirror tetrahedron (s,t,−st)/√3 has the *same* Gram matrix. Hence it achieves the same MC₃ cut optimum even though the third coordinate now represents the negative of the product sign. In uniform coordinates both tetrahedra have mean zero and covariance I/3; only the signed triple product distinguishes their readings. In fact on the eight sign triples, any law with zero means and zero pair correlations has probability (1+θ·stu)/8 for signs (s,t,u), by the eight Walsh characters. The only unread coefficient is θ=E[stu], and the two tetrahedra are its endpoints. This is a literal finite analogue of the [Padé discriminant example](https://github.com/eliottcassidy2000/math/commit/cc9e9cf4ea5470650050b61d86b2775baa6175b3): pairwise independence is compatible with one fixed triple relation. It does not identify the Galois characters with arbitrary geometric reflections.

## What the wedge does and does not do to factoring and PH

Define the decision language “n has a factorization n=ab with 2≤a≤B and b≥2,” with n in binary and n≥2. A yes certificate is (a,b). A no certificate is the complete prime factorization: verify the prime labels using [AKS](https://annals.math.princeton.edu/2004/160-2/p12), and either n is prime or every prime factor exceeds B. The factorization list has polynomial bit length. That is the exact NP ∩ coNP statement for this decision question, not a claim that searching for the factorization is itself a language in both classes or that it is in P. Threshold queries recover a least factor by binary search and hence recover the factorization by repeated division.

In the frieze version use any odd M>2n². With the input ranges enforced the centered reading of the product cannot wrap. Sign and swap are quotient moves, not certificates; the order a≤b can be chosen here because the product test is symmetric and a smaller factor witnesses the threshold. The explicit wedge would have exponentially many entries in the input bit length. Its compact matrix identities merely check a proposed witness; they do not compute one. The nonunit marks are indispensable if one instead takes modulus n itself.

More generally consider a quantified Boolean or finite-register arithmetic predicate with a deterministic circuit for its local gates, encoded by these frieze rows with fixed bit/range guards. Write R(x,z) for the check of its complete **unique**, total wire extension. For each x and predicate on its output, the two expressions
```
∃z (R(x,z) ∧ Accept(x,z))
∀z (R(x,z) ⇒ Accept(x,z))
```
agree exactly. Thus append z to the existing final block with the appropriate polarity instead of creating a new alternation. This is the arithmetic-frieze version of the [marked tournament hierarchy transfer](https://github.com/eliottcassidy2000/math/commit/a8f5a48e65e110d4d945a3d750687c37d18a3d17). Do not apply it to a witness of factor discovery or a freely chosen wedge phase: neither is generally the unique computed output. Quantifier alternation is about which choices depend on which earlier marks. Swapping two existential factor coordinates can be valid; collapsing an adversarial phase while letting the final player choose its recovery generally changes the sentence.

The [selective factor-bank archive](https://github.com/eliottcassidy2000/abstract-structures/commit/f518efd79a5354d27a693060b0e7aca1ad65757f) similarly distinguishes verifying private incidences from constructing an anchor. The [weighted staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f1acf6) and [marked Newton repair](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023) keep allowed support separate from a relation's identity. The [factor-step numeral archive](https://github.com/eliottcassidy2000/numerology/commit/da87efc0162e2acb2cda2a1a1f416df8ca293f4b) is only a shared-number sighting. The common proof move is fixing a marked frame before projecting, not a collapse of the polynomial hierarchy or a construction of an absolute shtuka.

[Companion replay](../04-computation/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.js) checks the matrix identities, the 32/64 optima, and the rational pair calibration.
