# Cycle 84/223 — exact adaptive linear budget for disjoint multilinear products

The complexity motif in [note 000017](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000017-index-of-encryption-and-complexity-notes/README.md) motivates a pure finite-field decision problem. We study only disjoint blocks of scalar variables, no cryptographic function, construction or security claim.

## Theorem (all finite fields, all degree profiles)
For an unknown vector x in F_q^n, q=p^e, consider
[
F(x)=\sum_{i=1}^m c_i\prod_{j=1}^{k_i}x_{ij},\quad k_i\ge2,\ c_i\ne0,\ n=\sum k_i.
]
Blocks have distinct variables. To determine the exact value of F by querying arbitrary F_q-valued linear forms, the optimal FIXED query count is n, while optimal worst-case ADAPTIVE count is exactly n-m+1. Just two batches of adaptive queries suffice, and for m>=2 they are strictly better than any fixed bank.

Upper: read the first k_i−1 coordinates of each block (n−m queries total). Now F is a single known linear form in the remaining coordinates; read it, or skip if zero.

Fixed lower: the kernel of a successful bank consists only of periods of F. If u has a nonzero entry in block i, polynomial F(x+u)-F(x) has a nonzero coefficient c_i u_ij on the degree-(k_i−1) monomial missing j in that block. No other block contributes that monomial as k_i>=2 and supports disjoint. Such multiaffine polynomials are uniquely determined by their function on F_q^n (degree<q in each variable). Thus no nonzero period, and rank of the bank is n.

Adaptive lower: use the EXACT fiber cardinalities. Set A=prod_i (q^(k_i−1)-(q−1)^(k_i−1)). For any nontrivial additive character the sum on block i equals q(q^(k_i−1)-(q−1)^(k_i−1)): sum over its last variable first, giving q if preceding product zero, else zero. Multiplication by c_i does not change the result. The joint character sum factors over independent blocks and equals q^m A. Fourier inversion gives
[
N_0=q^{n-1}+(q-1)q^{m-1}A,\qquad
N_s=q^{n-1}-q^{m-1}A\quad(s\ne0).
]
A is a p-adic unit since each factor is (-1)^{k_i} modulo p. Since n>=2m, all fibers have exact p-adic order e(m−1). Any leaf of a deterministic linear decision tree of worst depth D is an affine flat of dimension at least n−D, possibly larger when queries dependent. If correct, each leaf lies in one fiber. Thus every fiber size is divisible by q^(n−D); the exact valuation forces D>=n−m+1. Together with the algorithm this closes all degree profiles. This is a resource obstruction from arithmetic divisibility of each output fiber, without needing to classify maximal monochromatic flats.

### Exact constraint on optimal trees
At optimal depth D=n−m+1 the full-rank deepest leaves have size q^(m−1). All other leaves have size divisible by q^m. Therefore the number of smallest leaves yielding EACH symbol is congruent modulo q to −A≡(-1)^(n+1) mod q, for zero and nonzero symbols alike. In particular at least one smallest leaf per output is forced when n odd, and at least q−1 per output when n even. This is a constraint on any optimal tree, not a lower bound on storage alone.

If nonzero linear terms in extra disjoint coordinates are added, fixed cost becomes n+1 (one combined linear form suffices), while adaptive cost stays n−m+1 by including that linear form in the final read; lower follows by restricting the extra coordinates to zero. This qualification pertains to at least one nonlinear block. For only a nonconstant linear form the cost is one.

## Finite controls
Exact adaptive depth computed on all projective linear forms recursively minimizing the worst child among affine fibers, with the point set as memo key. Eleven cases all match: F2 degrees [2],[3],[4],[2,2],[2,3],[3,3] give depths 2,3,4,3,4,5; F3 [2],[3],[2,2],[2,3] give 2,3,3,4; F5 [2] gives 2. F2 cubic+cubic has level cardinalities 50 and14, v2=1, forcing depth 5 on six variables. Over F3 degrees [2,3], counts111,66,66 force depth4 on five variables. Separately checked the counting formula over F4 for [2],[3],[2,2],[2,3],[3,3] by exact enumeration. The last gives counts1612,828,828,828 with exact v2=2.

## Historical roots and peer mechanism
- [March linear prediction ceiling / A² fingerprint](https://github.com/eliottcassidy2000/math/commit/10dea90fb60f59711100ea368ad9518f004feca5): fixed linear prediction misses the adaptive gain even though every disjoint block is elementary.
- [July LEM-031 factorized frame character distribution](https://github.com/eliottcassidy2000/math/commit/ccd1c37b9b31a9ca106f2bcfa5d2d01db7aa6064): exact character product yields all output levels, not merely a moment.
- [October Camion p-adic count interpolation](https://github.com/eliottcassidy2000/math/commit/be53c09bdd7c5fb3778279008cbbd5b3f19c2e45): exact divisibility of a finite count is upgraded to a sharp query-depth obstruction.
- [Session 010 quadratic Witt-query theorem](https://github.com/eliottcassidy2000/math/commit/1c97edbced1d36c11ed9e23b3a435ed04e1cff5a) is the degree-two split special case; here all degrees coexist, with one independent block contributing one q factor irrespective of its degree. Peer matrix spike rank/multiplicity and finite gluing entropy results similarly retain the actual physical affine level, rather than a feature average.

This is an exact finite-field linear-query model. It is not an unrestricted complexity lower bound, a proof of polynomial hierarchy noncollapse, or a solution to Chan–Pak.
