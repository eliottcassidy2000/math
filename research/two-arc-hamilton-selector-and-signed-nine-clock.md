# Two named arcs, a ±100 Hamilton selector, and the signed nine-clock return

Inputs: [atlas: named tournament XOR reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-switching-plaquettes-rule90.md), [toothpick reflection and active ports](../05-knowledge/results/tournament_joint_parity_20261102/toothpick.md), [the two-shore matching chart](fus-two-shore-matching-nine-clock-joint-law.md), [CM19 unit clock](../05-knowledge/results/ramanujan_pell_divisor_frontier_20261207/CM19.md). Exact finite models and an infinite family of constructions, not a claim to settle Chan–Pak or a toothpick bijection.

## The four-way selector

Start with arrows increasing on {0,1,2,3}, except reverse 02. Independently reverse the named arcs 01 and 23. In switch order 00,10,01,11 the sorted-score vectors are 0222,0123,1122,1113, and the Hamilton counts are 3,1,5,3. The two corners with 3 are distinct tournaments (source vs sink), and retaining only the numerical response identifies them in every uniform tournament substitution, not just in this host.

On four vertices there are 240 labeled two-faces (15 choices of variable pair, 16 assignments of fixed arrows). Precisely 24 contain all four classes: the variable arcs are disjoint and the four fixed crossing arrows have odd parity measured from the first pair toward the second. All eight fixed patterns per disjoint pair qualify. With disjoint variables, XOR tests on the other two cuts change together under either single switch; taking both switches is invisible to all three cut bits. Even the parity observer and Hamilton count together still identify the two converse corners of count 3.

Finite proof of the census: assign bits to lexicographic pairs, a 1 reversing the increasing orientation. For each i<j and each base mask with i,j bits zero, take the four masks xor 0,2^i,2^j,2^i+2^j. Their sorted outdegree signatures are keys. Of the 16 faces for representatives (01,02) and (01,23), respectively 0 and 8 give four distinct keys (the other edge choices are relabelings). For the second representative the successful base masks are exactly the odd-weight masks supported on bits 1,2,3,4. The rule is checkable by counting each vertex's wins from the six bits.

## Uniform insertion: the full affine response

Write P_r(T) for the number of ordered covers of its vertices by r nonempty directed paths. All four-vertex tournaments satisfy
```
(P_1,P_2,P_3,P_4) = (H, 12+2H, 36, 24).
```
Indeed P_2 counts six ordered 2+2 splittings and twice the sum of Hamilton counts on the four triples; a cyclic triple gives three instead of one. The four signatures give H=1+2c, where c counts cyclic triples. For P_3 choose one of six directed edges and order the resulting three paths. For P_4 order the singletons.

In a host tournament with vertex 0 marked, replace 0 by T and give every vertex of T the same outside arrows as 0. Let h_r count valid host words that contain all outside vertices once and r identical copies of 0, with no adjacent zeroes. Each full path splits uniquely into its host word and r ordered local paths. Thus the count is A H+B, with A=h_1+2h_2 and B=12h_2+36h_3+24h_4. The difference between the extreme corners is 4A, in an otherwise unchanged host.

All specifications below start from increasing arrows on the indicated host and reverse exactly the listed edges. The host-word counts are obtained by permuting the outside vertices and inserting zeroes into distinct gaps (including ends), then testing each consecutive arrow. An independent subset DP on each expanded tournament verified all 12 final counts.
 
| Host order | Reversed arrows | (h1,h2,h3,h4) | Gain A | Counts for H=1,3,5 |
|---|---|---|---:|---|
| 5 | 01,02,04,13 | (9,5,0,0) | 19 | 79,117,155 |
| 5 | 03,14 | (13,6,0,0) | 25 | 97,147,197 |
| 7 | 01,03,04,05,06,14,15 | (65,49,0,0) | 163 | 751,1077,1403 |

The middle line realizes **prime Hamilton counts 97 and 197** on the same eight labels with exactly two disjoint arcs reversed. The two other corners have 147. All four expanded tournaments are strongly connected (the five-vertex host is strongly connected, and its marked vertex lies on a directed cycle). Among uniform insertions, a host of order less than five cannot give that 100 gap: the maxima of A at orders 2,3,4 are 1,5,11 by the same word test. The outer rows give 19 and 163 as integer gains, not as modular invariants of the hosts. See [Chan–Pak, tournament Hamilton-path conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) for the underlying Hamilton spectrum problem; the result here preserves a named pair of switches.

### A recursive family with a port rule rather than just a count

Take ordered sums of any number of four-vertex tiles: all arrows go from an earlier tile to a later one. Let Q_r count r labeled paths allowing empty paths. Each path passes through the tiles in order. Its local pieces can be concatenated uniquely, so Q_r multiplies under ordered sum. In particular Q_2=P_2+2H, and this number on a tile is 4H+12. Insert the entire ordered sum into the gain-25 host. Since the host never admits three runs, the resulting tournament is strong and has
```
H_global = product_i(H_i) + 6 product_i(4H_i+12).
```
For two tiles H=1 and 5 this gives 3077, checked by subset DP. This gives a reusable recursive pair family with a two-state boundary ledger; it does not inherit the geometric toothpick count. The **literal** reuse from the toothpick archive is to keep the ordered boundary ports before folding out the interior. Extra resolution would need nonuniform attachments, since count-3 converse tiles have the same entire ordered-cover vector.

## What fixes the sign of the nine-clock?

In the F=U+S shore chart a clean matching is σ in S3, a mixed matching is a cell (i,j), and attachment means σ(i)=j. Consider a symmetric weighted walk retaining the clean-to-mixed and mixed-to-clean probabilities of the degree-six switch walk (1/2 and 1/3). While remaining mixed, use a mixture with weight t of the rook rule (change exactly one coordinate) and weight 1−t of the opposite rule (change both); both are uniform on four options. The latter is a different allowed move set than the single-switch rook graph. Their mixture leaves the two-state shore eigenvalue exactly +1/6.

The normalized 3×3 rook and opposite kernels have eigenvalues respectively 1/4 and −1/2 on row/column contrasts, and −1/2 and 1/4 on the doubly centered arrays. Clean attachment excites only that last component: the 0–1 matrix of a permutation minus the flat matrix has zero row and column sums, so as a vector on *mixed cells* it is **doubly centered**. Thus the physically correct partner eigenvalue is **λ=t(−1/2)+(1−t)/4**, not the row/column eigenvalue. In particular the actual switch walk is the rook endpoint t=1 and gives λ=−1/2. The row/column eigenmode does not couple to clean permutations.

Starting from identity, conditional on ℓ consecutive mixed states, apply the mixed kernel ℓ−1 times to the initial uniform measure on the three occupied cells. The final mixed-to-clean step selects uniformly from the two incident permutations. If τ agrees with identity in k positions, the return probability is
```
Pr(τ | ℓ) = 1/6 + (k−1) λ^(ℓ−1)/6.
```
Identity contributes +λ^(ℓ−1)/3, the three transpositions contribute zero deviation, and both 3-cycles contribute −λ^(ℓ−1)/6 each. Hence TV is |λ|^(ℓ−1)/3. Any single original-pair-survival event contains identity and one transposition, but neither 3-cycle, so that one bit detects the entire TV. At the actual switch walk (t=1) the signed survival excess is (−1/2)^(ℓ−1)/3.

Forgetting duration means taking a **signed** average over geometric exit time with parameter 1/3. The survival excess is 1/[9(1−2λ/3)]; its TV ranges from 1/12 to 2/15 across this family despite an identical shore clock. By contrast, the mean *conditional* TV at t=1 is 1/6. Thus the deficit −1/12 for nonsurvival is an ordinary convergent resolvent of a negative mode, not zeta regularization. The resemblance to ζ(−1) is numerical; the shared design question is which signed fine-scale contributions were discarded by a coarse read.

## CM side: what the pi comparison actually transports

For the two class-number-one CM points with discriminants −19 and −163, the natural shared extraction is the leading cusp pole of j. With q=−exp(−π√d), the j-values are −96³ and −640320³. The expansion j=q⁻¹+744+196884q+… gives exp(π√d)=a³+744−196884exp(−π√d)+O(exp(−2π√d)). This is a cusp approximation with a controlled signed next term, not the same transform as geometric excursion averaging. The literal overlap is that both d labels occur as exact gains in the host-word count; neither gain was obtained by CM reduction or via the order-24 unit at 19. For classical context see [Ramanujan's 1914 paper](https://ramanujan.sirinudi.org/Volumes/published/ram06.html) and [the modular j-function derivation of Ramanujan–Chudnovsky-type series](https://www.sciencedirect.com/science/article/pii/S0022314X22000580).
