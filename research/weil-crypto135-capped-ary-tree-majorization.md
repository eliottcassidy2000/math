# Capped full p-ary expansions: universal leaf-mass majorization (directory 135)

Input: [source overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000135-ggm-depth-necessary/README.md), ordinary abstract branching-depth observation only. We study finite prefix trees as probability partitions, not generators, cryptographic bounds or their implementations.

Let p≥2, H≥1 and 0≤n≤C_H=(p^H−1)/(p−1). Start with a root of probability mass one. Every expansion replaces a leaf at depth d by p children of mass p^(−d−1); no leaf may have depth >H. Every full p-ary tree with n internal vertices has L=1+(p−1)n leaves. Let i_d count internal vertices at depth d, A_d=Σ_{j≤d}i_j.

**Theorem.** Expand the first n internal positions in depth-first preorder of the complete height-H tree (D), or the first n in breadth-first order (B). For every feasible tree T,
                         A_d(D)≤A_d(T)≤A_d(B)  for every d.
Hence its probability vector (sorted leaf masses) satisfies
                          masses(D) ≻ masses(T) ≻ masses(B)
in the ordinary majorization order. In particular D minimizes and B maximizes every Rényi entropy of positive order, including Shannon and min-entropy. The result holds for every p, n, H, not only dyadic trees.

## Proof: a marked preorder word has extremal prefix and suffix

For a complete p-ary internal-position tree of height h, mark a preorder position when its depth≤d. Let W_(h,d) be its binary mark word, length C_h. For h=0 it is empty; for d<0 it is all zero; for h>0,d≥0 it is
                          W_(h,d)=1 W_(h−1,d−1)^p.
In such a word, among intervals of any fixed length k, the prefix has the largest number of ones and the suffix the smallest. Induction: W'=W_(h−1,d−1) has the stated bounds. Every cyclic interval in W' obeys the same bounds: if it wraps, its nonwrapping complement gives the opposite extremal bound, using the total count. Consequently in (W')^p an interval of length k=q|W'|+j consists of q full periods and one cyclic remainder, and its mark count is bounded by the prefix/suffix counts in that periodic word. Prepending the 1 never reduces the prefix count or increases the suffix count at fixed length k≤p|W'|; the full word is trivial. Any window including the prepended 1 is the prefix itself, which also exceeds the suffix. This proves the induction.

Write F(a) for the number of marks in the first a positions of a fixed complete subtree of capacity C. These bounds imply the two concentration inequalities for 0≤a,b≤C:
  F(a)+F(b) ≥ F(a+b)                    if a+b≤C;
  F(a)+F(b) ≥ F(C)+F(a+b−C)             if a+b>C.
The first compares a length-b window with the prefix; the second compares two windows of length C−a with the suffix.

Induct on H. For any expanded root distribute the n−1 further internal positions across p child trees. Each child can minimize its cumulative depth count by taking its own preorder prefix (induction). Apply the pair concentration inequalities repeatedly to two partially occupied children, replacing sizes (a,b) by (min(C,a+b),max(0,a+b−C)). This never increases the marked count and reduces the number of partially occupied children. At termination the full children, one possible partial child and empty children are precisely the occupancies of the preorder prefix. The same packing works for every mark depth, proving the first inequality simultaneously. The upper bound is A_d(T)≤min(n,C_(d+1)), attained by breadth first.

For a convex continuous f on [0,1], the change in sum_l f(m_l) caused by expansion at depth d is p f(p^(−d−1))−f(p^(−d)). Set g(x)=f(x)−p f(x/p). It is nondecreasing: for differentiable f, g'(x)=f'(x)−f'(x/p)≥0, and continuous convex functions follow by approximation (or monotone one-sided derivatives). Therefore g(p^(−d)) is nonincreasing in d. Summation by parts shows Σ_d i_d g(p^(−d)) is smallest for D and largest for B, since all totals n are the same. The leaf convex sums equal f(1) minus this expression. The convex-function characterization of majorization gives the asserted ordering. The limiting entropy orders follow by continuity.

## Examples and verification

For p=3,H=3,n=5, preorder internal profile (1,1,3) gives 11 leaves with masses: 2 at 1/3 and 9 at 1/27. Breadth first (1,3,1) gives 8 at 1/9 and 3 at 1/27. (The weights sum to one in both cases.) Thus preorder entropy is (5/3)log 3, breadth-first entropy (19/9)log 3; all positive Rényi orders obey the same ranking.

To independently check the depth inequality, enumerate all distinct internal profiles by summing p profiles at height H−1 and prepending one, plus the zero vector. Compare with the preorder prefix of the same total n at every depth. For p=2 through H=6, p=3 through H=4 and p=4 through H=3, 13,351 exact integer comparisons passed (including 1,828 binary height-six profiles).

## Archive joins

* [Returned-switch chronological Fuss–Catalan carrier](https://github.com/eliottcassidy2000/math/blob/18cc54b5ddd45b2a3504697de3e13826555adcd8/research/returned-tree-chronology-fuss-catalan-and-leaf-bias.md): ordered ternary slot trees have 1+2n vacant frontier slots. Conditional on a given chronology shape with depth cap H, the theorem gives the sharp deterministic extreme for the distribution obtained by a uniform child-choice walk to those slots. This is not the actual uniform-history law on named switch trees.
* [Deterministic broadcast leaf banks](https://github.com/eliottcassidy2000/math/blob/18cc54b5ddd45b2a3504697de3e13826555adcd8/research/heraclitus-tree-broadcast-optimal-deterministic-leaf-banks.md): balanced allocation minimizes linear estimator variance for fixed-depth leaf selection. The new opposite extreme is a variable-depth full frontier, where breadth-first and preorder bound *all* convex mass costs.
* [Primitive-triple ternary filtration](https://github.com/eliottcassidy2000/math/blob/18cc54b5ddd45b2a3504697de3e13826555adcd8/05-knowledge/results/ternary_triples_20260925.md): the ternary address tree has a guarded arithmetic map distinct from unrestricted branching. Our p=3 bounds give exact structural outer envelopes for unguarded full frontiers; they do not certify the arithmetic contraction guard.
* Peer [Sierpinski tournament tower partial-image ranks](https://github.com/eliottcassidy2000/math/commit/b835229139a61bfb604802ae6f598a0e23bbf996): the union of leaf paths determines the named support of a read. Our leaf-mass order instead prices the full frontier of a prefix support at fixed internal-node budget. Same rooted addresses, distinct observables; no equality of rank and entropy is claimed.

No claim about the cryptographic source's main bound or any open conjecture is made.
