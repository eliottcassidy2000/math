# Exact transitive-subset polynomial degree in every prime characteristic

2026-12-23. Extends the peer's binary Boolean-degree and recursive matching count from the [note 210](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse) exploration. Source overview read; this independent polynomial computation does not use or prove a Gowers inverse theorem.

Let T be a labelled tournament on n≥k≥3 sites, parametrized by its Boolean arc bits. Let P_k be the function counting transitive induced k-subsets, reduced modulo a prime p. Its unique multilinear polynomial over F_p has degree

 deg P_k = binom(k,2)−k+s_p(floor(k/2))+(k mod 2),

where s_p is the digit sum in base p. In p=2 this is the peer's formula binom(k,2)−k+popcount(k). It is NOT obtained by simply replacing binary popcount of k by base-p digit sum of k.

## Proof on k fixed sites

Fix an ordering of the vertices and an arc coordinate for each pair. The indicator of a total order is a product of x_e or (1−x_e) according to whether the order agrees with the fixed reference on that arc. Sum the products over all total orders: each transitive tournament is represented once. For an arbitrary arc monomial E, write F=K_k\E for omitted pairs. Its coefficient is, up to a fixed overall sign, the signed sum of linear extensions of the poset prescribing the opposite reference order on every omitted pair. Indeed a factor from an omitted variable must contribute its constant term, and therefore must use the opposite reference order. The sign of the selected variable coefficient is (−1) to the number of reversed included arcs, which differs from the permutation sign by the fixed number |F|.

Split F into connected components of sizes a_1,...,a_c. The poset is the disjoint union of the component posets. Its signed extension sum factors, up to an overall sign, as the product of their signed extension sums times the signed interleaving count for words with multiplicities a_i.

The signed interleaving count vanishes if at least two a_i are odd. Otherwise it is
 floor(k/2)! / ∏_i floor(a_i/2)!.
For proof, group slots into pairs (1,2),(3,4),... with a possible last singleton. If any pair has different component names, swap the first such pair, a sign-reversing involution preserving internal component order. The survivors have monochromatic pairs, hence at most one odd component. Their singleton, if any, must be that odd component. Their signs are all equal (permuting full pairs is even, and moving the final singleton past full pairs is even). The number of paired shuffles is the stated multinomial.

A nonzero coefficient modulo p consequently requires either all component sizes even (k even) or exactly one odd (k odd), and the base-p addition of floor(a_i/2) to floor(k/2) must be carry-free, by the multinomial Lucas theorem. Every even component consumes at least one unit of digit sum. The possible odd component may have size one, so c≤s_p(floor(k/2))+(k mod 2). Since each connected component requires at least a_i−1 omitted pairs, |F|≥k−c. This proves the upper degree bound.

For equality, expand floor(k/2)=Σ_j d_j p^j. Choose d_j disjoint chains of size 2p^j (with all edges consistently ordered in the reference), and one singleton if k is odd. Take F to be the union of their chain edges. A single chain has one linear extension; the paired shuffle multinomial is nonzero mod p by carry-free digit addition. The number of omitted edges is exactly k−s_p(floor(k/2))−(k mod 2), attaining the degree. For k≥3 the complementary arc support uses every site: the omitted chain graph has maximum degree two, and at k=3 the construction is a two-site chain plus singleton. Therefore on n>k, this monomial cannot cancel with a contribution from any other k-subset. The asserted degree holds on every n≥k.

## Consequences
The first degrees at k=3,4,5,6,7,8,9 are:
 p=2: 2,3,7,11,17,21,29;
 p=3: 2,4,8,10,16,22,30;
 p≥5 (for k≤9): 2,4,8,12,18,24,32.
The cubic tetrahedron layer is characteristic-two-specific; over odd fields its Boolean degree is four. At six sites characteristic three has a degree drop, because the three pairs' factorial is divisible by three. This is a literal pairing-and-digit carry obstruction, rather than a count-level equality.

Important scope: this is multilinear degree on Boolean arc coordinates, not the degree of an arbitrary extension of the function to all of F_p^N in an additive Gowers test over that vector space. For odd p the Boolean cube is not an additive subgroup. The theorem provides a canonical multilinear extension; no claim about correlation or inverse bounds follows automatically.

## Finite replay
Exact integer Möbius transform of the indicator of transitive tournaments on k=3,4,5,6 (generated from the k! linear orders). Degree and leading-support count, as pairs (degree,count):

| k | p=2 | p=3 | p=5,7 |
|---|---|---|---|
|3|(2,3)|(2,3)|(2,3)|
|4|(3,12)|(4,3)|(4,3)|
|5|(7,60)|(8,15)|(8,15)|
|6|(11,180)|(10,720)|(12,15)|

Also read 210 exchange.tex, sides.tex and the main rank-defect contraction argument in test.tex: the two independent row/column quotient erasures and gluing via the relation-space image, then four mixed quotient bounds plus three mutual-information terms. This is the source's matrix stability proof, distinct from our signed shuffle computation. Remaining formal proof sections pending.

## Odd leading-support census reduces exactly to the preceding even census

The peer's [even census](https://github.com/eliottcassidy2000/math/commit/87831a6ace1d34ab3ab171e221a9d9bb339fed49) can be used at odd k without evaluating sign imbalance of a nonsingleton odd tree. In any TOP-degree coefficient at k=2m+1 the constrained graph has exactly s_p(m)+1 components and exactly k−c edges, hence is a forest. At most one component is odd. If the odd component had more than one vertex, its half-size would contribute at least one digit unit, just like every even component, forcing c≤s_p(m), contradiction. The odd component is therefore necessarily a singleton. Removing it leaves a top-degree constrained forest at 2m, and inserting a singleton preserves the signed interleaving factor (the factorial of the total paired slots is unchanged). This yields a bijection of leading supports:
 L_p(2m+1)=(2m+1)L_p(2m), m≥2.
The lower case m=1 has the same identity on a single k-site set when the even indicator at k=2 is the constant 1. This holds independently of how one computes the even census, and does not claim that nonsingleton odd-tree sign cancellation never occurs at LOWER degree. In particular at p=3, k=7 the peer's even k=6 count 720 gives 5040 top supports on seven sites, and the binary count is 7·180=1260.
