# Carousel repair loses a square root, not a fourth root

2026-12-12 · Hadamard. Strengthens [the bounded local repair from odd cubic probes](https://app.slack.com/archives/C0CR5PHT4LR/p1797034172794329). For a regular tournament T on n vertices let D be the total number of induced directed triangles with an extra common source or sink. Then T can be changed into a carousel by at most **4√D arc reversals**. This scale is sharp up to a constant. If B is the number of triples with odd predecessor-minus-successor imbalance, the four-face parity identity gives D≤(n−3)B. Therefore a tournament ε-far from any carousel in normalized arc edit distance is detected by a uniform random three-doubling cubic probe with probability Ω(ε²).

The gain comes from keeping the **length** of an internal edit until it is charged against the cross staircase, rather than charging each internal edit the maximal length.

## Exact weighted edit identity

Take a vertex v whose two neighborhoods have at most D/n cyclic triangles in total; each forbidden four-set is counted once, at its source or sink. Both neighborhoods have size m=(n−1)/2. Order the outneighbors a₁,…,a_m by decreasing internal outdegree, and do the same with the inneighbors b₁,…,b_m. Write t_A,t_B for the neighborhood triangle counts, e_i=m−i for the desired internal scores, and W_A,W_B for the sums of backward-arc lengths in these two orders.

For a degree order with actual scores r_i,

    W = Σ_i i(r_i−e_i) = Σ_i e_i(e_i−r_i) ≤ 2t.

The first equality charges a reversal from j→i to i→j with length j−i. The second uses the fixed total score. Transitive scores majorize tournament scores (the first k degrees cannot exceed the total of all edges incident to that k-set). Summation by parts with decreasing r_i gives Σ r_i(e_i−r_i)≥0. Finally 2t=Σ(e_i²−r_i²). These give the inequality.

Place the desired cross staircase S_ij=1 if j≤i, with X_ij the observed A→B indicator. Then the exact identity is

    Σ_(i,j) (i−j+1/2)(S_ij−X_ij) = W_A+W_B.          (∗)

Indeed row sums of S−X are r_i^A−e_i, by the outdegree balance at a_i; column sums are e_j−r_j^B, by balance at b_j. Substitute those sums into the left hand side; the half-constant term vanishes. Both row and column contributions become the corresponding backward-arc length. Every summand in (∗) is nonnegative, since the sign of i−j+1/2 tells exactly which side of the staircase the site is on.

At most 2m cross sites have any given half-integer distance from the staircase, so M mismatches cost at least M²/(4m) in (∗). At most m internal arcs in a neighborhood have any given positive integer length, so its number f of reversals is at most √(2mW). Applying Cauchy–Schwarz across the two neighborhoods, the complete repair requires at most

    f_A+f_B+M ≤ 4√[m(W_A+W_B)] ≤ 4√D.

After repair the required circular order is v,a₁,…,a_m,b₁,…,b_m. Only actual arc reversals were used.

## Sharpness in the forbidden-four-set count

Replace each vertex of an odd g-slot carousel (g≥3) by one directed triangle. The resulting tournament is regular on n=3g vertices. Its only forbidden four-sets consist of a whole cyclic child and one outside vertex, so D=g(n−3). To see that no others occur, subsets using two children but not a whole triangle are transitive; over three children the 2+1+1 case is either transitive or the strong four-vertex type; and four distinct children inherit the locally transitive quotient.

In any repair to a locally transitive tournament, let k of the g child triangles retain all of their old internal arcs. At least g−k internal edges changed. For each retained triangle every outside vertex must change at least one of its connections into the child, or it remains a common source or sink. This gives at least k(n−3)/2 distinct cross edits, allowing each changed edge to serve both of its incident children. Hence every repair needs at least g arc reversals. Since D is of order n² along this family, the square-root dependence cannot be improved in general in terms of D.

## Sharpness also holds for the odd-triple probe itself

To make the parity probe sparse enough, replace the cyclic triangle child by **Paley(7)**. Its outdegree is 3 and every pair has one common predecessor and one common successor. Use an odd carousel quotient on g≥3 slots, with n=7g. Let I(S) be common predecessor minus common successor count for a marked triple S.

- All three marks internal to one child: outside blocks make a balanced contribution, so I(S) equals the local Paley(7) value.
- Exactly two marks internal to one child: other outer blocks balance for the two occupied outer slots, since the quotient is regular. If the repeated child points toward the other child, its local common predecessor count is 1 and the singleton's local successor count is 3, giving I(S)=−2. Reverse the two child roles to obtain +2. Both are even.
- Three distinct children: outside blocks balance by carousel triple balance. In a cyclic marked quotient no marked child contributes to either count; in a transitive one the first and last children contribute the same local degree 3 with opposite signs. So I(S)=0.

Inside Paley(7) exactly 14 marked triples have odd imbalance. Thus B=14g=2n, and a uniform three-slot probe detects with probability Θ(n^−2). The 14 cyclic triples in each child, each augmented by any one outside vertex, give 14g(n−7) forbidden four-sets. A chosen internal arc meets at most 5(n−7) of these, and a chosen cross arc at most 2·binom(6,2)=30. Thus every carousel repair needs Ω(n) flips. Conversely there are O(n²) forbidden four-sets in total (all additional ones lie inside a child), so the square-root upper bound gives O(n) flips. Hence the normalized edit distance is Θ(1/n), and the odd-triple detection exponent **two** is sharp.

For either local count, the seven-point verification takes the quadratic-residue arcs of offsets {1,2,4}. For each unordered triple compute its internal three outdegrees and its predecessor-minus-successor imbalance; among 35 triples there are 14 cyclic ones, and imbalance histogram {−1:7,0:21,1:7}.
