# One root, two-point addresses, and the four/ten theorem

This follows the [nested 3/4 and 10/11 reciprocity chart](../f1_reciprocity_petersen_paley_20261130/README.md), [five strong four-tile stars](../h25_children_f1_hecke_20261130/GEOMETRY.md), [ten-address Hoffman–Singleton decoder](../collatz48_ogg_carries_hoffs_ten_20261130/README.md) and [binary Moore matrix automata](../moore_binary_matrix_automata_20261203/README.md). Distinguish orders, path counts, and numerical addresses: the two excluded heights 7 and 21 give (3,10) under (H−1)/2 and (4,11) under (H+1)/2. The marked rooted inclusions below make those numbers literal orders as well, but do not prove those exclusions.

## I. Classify the exact exterior-pair addressing rule

A ground set G of size m in a finite field F_q is a perfect pair-sum chart if the sums of its unordered distinct pairs give F_q minus zero **exactly once**. Thus the point count of the coordinate-set model of Gr(2,m) is q−1; adjoining the same root 0 completes the field. This is an additive addressing condition in an ordinary field, not the claim that the vector-space Grassmannian over that field has binom(m,2) points.

**Theorem.** The possible (m,q) are exactly (2,2), (3,4), (4,7), (5,11), and (6,16). There is no (m,q) with m≥7.

Proof for odd characteristic. For additive characters χ put F(χ)=∑_{g∈G}χ(g). Expanding the square over ordered pairs yields, for every nontrivial character,
\[
 F(\chi^2)=F(\chi)^2+2 .
\]
Doubling permutes the nontrivial characters in odd characteristic, so these values are periodic points of z↦z²+2. If |z|>2, then |z²+2|≥|z|²−2>|z| and the orbit escapes. All |F(χ)|≤2. Parseval gives the mean of |F|² over nontrivial χ as m(q−m)/(q−1)=m−2, using q=1+binom(m,2). Hence m≤6. As q is odd and m≥2, only m=4,5 remain. Examples are {0,1,2,4} in F7 and the nonzero squares in F11.

Proof for characteristic two. Every χ² is trivial and F(χ) is integral, so m−2=s². Then
\[
 2q=(s^2+s+2)(s^2-s+2).
\]
Both factors must be powers of two; for s≥3 they are distinct positive numbers of ratio strictly below two. This is impossible, leaving s=0,1,2 and therefore m=2,3,6. The full F2, the three nonzero elements of F4, and the six one-positions of the quadratic x₁x₂+x₃x₄ in F2⁴ give examples. In the last case each nonzero derivative has weight eight; since the support has weight six, its intersection with each nonzero translate has size two. This is precisely one unordered pair per nonzero sum. No result on exponential Diophantine equations is required.

**Exact normalized grounds in the odd cases.** At q=7 a ground set of size four without zero would contain a distinct antipodal pair, so zero is forced. Put p_k=∑g^k. Expanding ∑_{a<b}(a+b)^k gives (m−2^(k−1))p_k plus terms in lower power sums. At q=7 the first two coefficients are nonzero and the first two sums of all nonzero field elements’ powers vanish. Thus p₁=p₂=0, and the three nonzero ground elements solve x³=c; the ground is zero plus one of the two cubic-root cosets. At q=11 the first four coefficients (4,3,1,−3) are nonzero. Hence p₁=⋯=p₄=0. Newton identities give x⁵−c for the ground polynomial. The roots are distinct, hence c≠0 and the only grounds are the squares and nonsquares. This proves the old F11 chart is forced up to multiplication by a nonsquare under the exact sum rule, not just one good choice found by search.

**The characteristic-two branch also has a classification.** Every size-six ground in F2⁴ is the small support of a nondegenerate quadratic Boolean function. For each nontrivial character F(χ)=±2, so each affine hyperplane meets the ground in two or four points. In the multilinear Boolean polynomial, the degree-three coefficients are the parities on coordinate 3-flats through zero, and the degree-four coefficient is total parity; all vanish. The derivative in every nonzero direction has weight eight, so the quadratic polar form is nondegenerate. Conversely each such quadratic of weight six has these balanced derivatives. There are 28 nondegenerate alternating forms (20160 invertible bases divided by 720 symplectic bases; for the latter choose the two successive hyperbolic pairs in 15·8·3·2 ways). For each form 16 linear offsets each allow exactly one choice of constant yielding weight six, by translation and complement. There are exactly 448 normalized grounds. The resulting orders 15/16 are genuine continuations of the pair-sum theory, but characteristic two has no Paley tournament defined by an antisymmetric difference predicate: −x=x.

**Robust version at the same nominal field size.** Let odd q=1+binom(m,2), and let h be the number of missing nonzero sums, counting multiplicities elsewhere as excess. The defect of the sum histogram from perfect coverage has ℓ₁ mass 2h. In the character recurrence this adds an error of magnitude at most 4h. If R is the largest |F(χ)| over nontrivial characters, then R²≤R+2+4h. Parseval still gives R≥√(m−2). For m≥3 this yields 4h≥m−4−√(m−2). A larger odd-field chart needs defects, not just a clever relabeling. The character recurrence is a spectral cousin of the quadratic matrix automaton: the doubling step comes from the diagonal terms when squaring an ordered pair sum, and character periodicity plays the role of a bounded recurrent state. The two specific polynomial maps, and their solutions, are not identified.

## II. Which root upgrades a triangle?

In odd Paley hosts orient by square differences. The three pair-points of a ground triple {a,b,c} are their total minus one ground point. On this triple the operation is a translation followed by negation, so it takes the ground triple to its converse. Thus cycles nest exactly. For the q=7 ground {0,1,2,4}, its sole directed ground triangle is {1,2,4}, and its pair points are {3,5,6}. They all beat 0; the rooted four-tile has three paths, not five. At q=11 the five cyclic ground triples form one orbit under square scaling and each gains a strongly connected fourth vertex at the same root. For example {1,3,5} gives pair points {4,6,8}, with the root beating only 4; the rooted four-tile has five paths. The punctured/full Paley heights at q=7 are 45,189 and at q=11 are 15745,95095, by subset DP. F4 itself can supply the three nonzero addresses but requires a different, nontranslation-invariant orientation to have a strong four-tile. Thus 3/4 and 10/11 intertwine twice, by address arithmetic and by an actual nested root, but there is no homomorphism carrying the whole odd height spectrum through these numerical shifts.

## III. Incidence gluing: five identical four-tiles leave exactly a square of regular completions

Let G be the squares in F11. On its ten pair-points use the sum chart, and attach root 0 with its Paley contacts. Keep the five four-site stars (all comparisons between pairs sharing a point) fixed. They all are the unique strong four-vertex tournament; they use 30 independent comparisons. Allow only the fifteen disjoint-pair comparisons to vary, as in the old Grassmannian test. Now impose the additional condition that all eleven outdegrees are 5.

**The completion space is exactly a two-bit square, not a large census.** At the Paley starting point the marked Petersen edges consist of two directed pentagons and five matching arrows from the square shore to the nonsquare shore. In residue labels the cycles are 1→5→3→4→9→1 and 2→6→7→10→8→2. The matching arrows are 4→2,5→8,1→6,9→10,3→7. Any regular completion reverses a set of these arrows with zero divergence relative to the starting orientation, hence a union of directed cycles. No marked directed cycle can use a matching arrow, which crosses only one way. The only directed cycles are the two whole pentagons, which reverse independently. This proves all four possibilities and the five-edge size of each minimum nonzero regular trade.

| Reversed pentagons | H on ten | H with root | directed triangles on ten | directed squares on ten |
|---|---:|---:|---:|---:|
| neither | 15745 | 95095 | 40 | 105 |
| nonsquare | 15465 | 93295 | 40 | 115 |
| square | 15395 | 92995 | 40 | 120 |
| both | 15565 | 92295 | 40 | 140 |

For the eleven-site graph, common out-neighbors of residue pairs (6,7) and (4,5) give (2,2) at Paley; reversing the nonsquare cycle independently changes the first to 1, and reversing the square cycle independently changes the second to 1. These two readings certify Paley as the **unique doubly regular completion** in this pinned family. Ordinary counts have nonadditive corrections: the square’s mixed H difference is +450 on ten, +1100 when rooted. Five local four-tile isomorphism types and even the full set of their labelled comparisons cannot see those changes.

Tiny cut tests exhibit another precise visibility boundary. In lexicographic ground-pair order induced by G=(1,3,4,5,9), the ten address labels are (4,5,6,10,7,8,1,9,2,3). Among the four punctured completions, **the entire collection of labelled entropy cuts of side size at most three gives only two profiles**. Two four-site cuts, masks 15 and 46, give readings respectively (8,7,8,8) and (7,8,8,6) in the table order and distinguish all four. The smallest cut with four distinct answers by itself has size five; mask 47 gives (9,8,10,6). Thus the next construction principle is testable: first specify overlapping local tiles, then classify divergence-preserving cycles of the unpinned comparisons, then use genuinely joint probes to select the intended global assembly. A mere affine address correspondence supplies none of those compatibility checks.

Run node audit.js to reproduce the counts, local rooting tests, regularity and entropy classifications. The finite classification of field orders and of the regular completion space has separate proofs above.
