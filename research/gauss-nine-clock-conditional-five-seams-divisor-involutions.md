# The five remaining seams, conditional on one connected Petersen

Use the [nine-clock local spanning-tree model and one-seam laws](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md). The repair tree T is uniform in KG(6,2). Let X_i be the number of tree edges crossing the deletion of the five duads containing symbol i. Condition on X_a=5, so the ten duads avoiding a carry a uniform Petersen tree, and each duad {a,i} attaches independently to a uniformly chosen disjoint pair J_i among the other four symbols.

**Joint law.** For b≠a let M_b count internal Petersen tree edges missing b, and let L_b=count{i:b∈J_i}. The vectors M and L are independent and
```
X_b = 10 + L_b − M_b,          sum L_b=10, sum M_b=9.
```
Indeed each internal edge uses four of the five unremoved symbols, and each outside leaf contributes one to the seam of its own named symbol, plus one for each member of its chosen pair. The exact joint probability-generating function is
```
( product_b z_b^10 ) · [product_i e2(z_j : j≠i)/6] · P(z^-1)/2000,
```
where P records the five missing-symbol counts of an internal Petersen tree. With m_lambda denoting the sum of distinct monomials of exponent type lambda, the complete polynomial is
```
P = 66 m_22221 + 30 m_32211 + 14 m_32220 + 13 m_33111 + 6 m_33210.
```
The adjoining exact replay exhausts just the 5005 nine-edge subsets of Petersen, testing connectivity by union–find and tallying all 2000 trees. This conditions on a named seam; it does not assert independence across seam counts.

## Consequences that neither marginal gives

For a fixed b, the edges missing b are the three disjoint edges among duads avoiding b. They form an induced matching. On zero-sum vectors the Petersen Laplacian inverse is (4I+A)/10; its transfer-current block on this matching is (3/5)I because there are no edges between distinct matching edges' endpoints. Thus M_b is Bin(3,3/5). The four eligible leaves contribute independently to L_b with probability 1/2 each. Hence
```
X_b | X_a=5  ~  10 + Bin(4,1/2) − Bin(3,3/5)
```
with independent terms. In particular X_b≥7: when one Petersen part is connected, every other part has at least three components. There is also a direct geometric obstruction to two being connected: connected induced subtrees of a tree have connected nonempty intersection, but the two Petersen parts intersect in a matching of three separate edges.

The five conditional seam counts sum to 51, have individual variance 43/25, and all distinct pairs have covariance −43/100 by symmetry and the fixed sum. The probability that a particular other seam attains 7 is 27/2000. Two specified other seams both attain 7 with probability 49/1728000: their internal three-matchings both occur in 49 of the 2000 trees (13 from type 33111, 36 from 33210), and exterior choices avoid both named symbols with probability (1/2)^2(1/6)^3. Three cannot attain 7, by the support of P. These are conditional marked statements, not counts of sphere types.

## The p²qr divisor chart: a best possible way to keep both marks

The [F=U+S divisor chart](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md) gives ten proper divisors as seven squarefree divisors plus a *tagged* copy of three primes, and keeps also the 3+4+3 q/r split. Let Q exchange q and r, and C reverse divisors, d↦N/d. Inside the connected deletion's Petersen chart use symbols s,t,0,1,2. For i=0,1,2 send p^i q↦si and p^i r↦ti. The four central divisors are assigned as follows:
```
p ↦ 01,   pqr ↦ 12,   p² ↦ st,   qr ↦ 02.
```
This makes Q the actual symbol swap (s t). The symbol involution (s t)(0 2) agrees with C outside the center and on the pair p↔pqr, hence on exactly eight vertices. The two exceptions p² and qr are the two central vertices it fixes. This is sharp *over all* Petersen automorphisms: Aut(Petersen)=S5 on the duads, and any nontrivial involution of five symbols fixes at least one vertex of the duad graph (a swapped pair is setwise fixed). Thus no graph automorphism can equal the fixed-point-free C; agreement on nine points of a ten-point permutation would force agreement everywhere. Adding the marked transposition of the two fixed central labels recovers C exactly, but it is not a Petersen automorphism. The arithmetic and geometric splits are retained only to the explicit extent in this dictionary. The tag is not an extra local spanning-tree switch or a conjecture about primes.

This pairs the earlier [different lifted Petersen erasure charts](https://github.com/eliottcassidy2000/math/blob/1e27e81d21b2f655d99ae5340c82456744294faa/research/gauss-petersen-hemi-icosahedral-erasure-arithmetic.md) with the present conditional tree, rather than identifying all ten-label partitions. Archive draws: [finite versus uniform computation](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md) distinguishes an exact census from a uniform classification; [marked triangle unique fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ph-unique-fibers.md) suggests independent leaf completions after conditioning; [projection and depth](https://www1.cs.columbia.edu/~rocco/papers/focs15.html) is an analogy for separating conditioned modes from their marginal projections, not an implication for PH.
