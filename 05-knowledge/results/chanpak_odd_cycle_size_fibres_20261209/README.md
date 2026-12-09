# Strong Chan–Pak sizes from a ledger of odd-cycle packings

Chan–Pak asks for a tournament of every positive odd Hamiltonian-path count except 7 and 21. Asking for a **strongly connected** witness for every odd \(N\ge23\) is stronger than the conjecture as stated. It is the right requirement on the main remaining lanes: if \(N=p\) or \(7p\), \(p\) an odd prime (and \(N\) admissible), any witness reduces to one nontrivial strong component by deleting singleton components. Indeed a tournament's strong components are totally ordered and their path counts multiply, and a component of count 7 is impossible. Singleton padding can then realize arbitrarily large orders, but not arbitrarily large *strong* orders. This is not a proof of the all-order conjecture.

## 1. What the odd cycles actually count

An individual directed odd cycle is an oriented degree-two Moore cycle after forgetting all tournament chords. The chords matter for its existence and for its overlap with other cycles. By [Rédei–Berge in the Grinberg–Stanley formula](https://arxiv.org/abs/2307.05569),
\[
 H(T)=\sum_{\Pi}2^{|\Pi|},
\]
where \(\Pi\) ranges over sets of vertex-disjoint directed odd cycles, including the empty set. Thus the count of paths is not the raw number of odd cycles. At orders 6 and 7 the formula is \(H=1+2(c_3+c_5+c_7)+4d_{33}\), where \(d_{33}\) counts unordered disjoint pairs of triangles.

The **universal cycles** here are those of odd length at least \(n-2\). Since at most two vertices remain outside such a cycle, it intersects every other odd cycle and always contributes exactly 2, on its own. Consequently
\[
 H(T)=H_{\mathrm{short}}(T)+
 \begin{cases} 2(c_{n-2}+c_n),&n\text{ odd and }n\ge5,\\
 2c_{n-1},&n\text{ even},
 \end{cases}
\]
where \(H_{\mathrm{short}}\) includes the empty packing, and for \(n=4\) the even formula is read with no short nonempty packing. This suggests a genuine **nonconstructive sufficient route**: exhibit a short-packing fiber whose long-cycle total has interval support, then show the resulting absolute intervals overlap across sizes. It is not enough that the short or long count attains its extremes independently. See the [prior full conflict-graph boundary](../chanpak_cross_problem_theorems_20261114/CONFLICT_GRAPHS.md).

## 2. Exact strong sizes in the first band, and a seven-value fixed-short band

[Busch’s exact strong floor](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) is \(3\cdot5^{(n-3)/3}\) for \(n\equiv0\bmod3\), \(5^{(n-1)/3}\) for \(n\equiv1\), and \(9\cdot5^{(n-5)/3}\) for \(n\equiv2\), \(n\ge3\). In particular the floor at order 8 is 45, so for \(23\le H\le43\) all strong witnesses are within the small census. In general there is a logarithmic upper limit on the strong size, \(n\le1+3\log_5 H\); increasing strong order cannot save a missing fixed target indefinitely.

By Camion's theorem it suffices to fix a spanning directed cycle \(0\to1\to\cdots\to n-1\to0\) and enumerate its chord orientations. The independent path-DP and cycle ledger agree in the replay. These are the **exact strong sizes** for the listed path totals:
 
| path total | strong orders |
| --- | --- |
| 23 | 6 |
| 25, 27, 29, 31, 33 | 6 and 7 |
| 35 | 7 |
| 37 | 6 and 7 |
| 39 | 7 |
| 41, 43 | 6 and 7 |

At 23 the possible order-six profiles \((c_3,c_5,c_7,d_{33})\) are exactly \((6,5,0,0)\) and \((5,4,0,1)\). The same path total comes from either eleven isolated choices of one cycle, or nine such choices plus a disjoint pair.

At order seven fix the entire short **cycle-type polynomial** by requiring \(c_3=12,\ d_{33}=8\); its contribution is \(1+24+32=57\). This single fiber has every odd total from 131 through 143, with \(c_5+c_7\) progressing from 37 through 43. In the fixed spanning-cycle chart a physical walk of monotonically increasing steps of exactly 2 is
\[
196,\ 1253,\ 1766,\ 739,\ 962,\ 746,\ 4841 ,
\]
using lexicographic free-pair bits from lowest bit up, 1 meaning reverse from increasing order. Every step flips three comparisons. Exhaustive reachability from all 131 boards inside this fixed chart shows no such +2 walk to 143 using only up to two comparisons per step. This is a statement about the chosen scaffold and fixed short fiber, not about all presentations, and not about moving with detours. It shows why demanding single-arc continuity is a potentially misleading premise in a nonconstructive proof.

## 3. A genuine lost length bit, and a multiple-of-12 obstruction

Use \(P_q(T)\) for ordered \(q\)-slot path covers, allowing empty slots. Specializing the cycle formula gives
\[
 P_q(T)=\sum_{\Pi} 2^{|\Pi|} q^{n-\sum_{C\in\Pi}(|C|-1)} .
\]
At order 7, masks 16069 and 16044 on the same fixed-cycle chart have profiles \((9,16,4,2)\) and \((9,17,3,2)\), both \(H=67\). This trades exactly one 7-cycle for a 5-cycle and preserves the short polynomial. Their difference in \(P_q\) is \(2(q^3-q)=12\binom q2+12\binom q3\).

Now insert either as a homogeneous block in a fixed external tournament, meaning each external vertex sees every vertex of the block the same way. Group Hamiltonian paths by how many nonempty visits they make to the block. The external placement patterns are identical in the two hosts, and multiply their ordered nonempty path-cover reads. The binomial coefficients above are exactly the changes in the reads for \(2\) and \(3\) nonempty visits (all other changes are zero). So **every** such homogeneous reader changes the absolute count by a multiple of 12, not by 2. The triangle wrapper with two outside singleton vertices reads \(H+P_2\) and witnesses the exact change \(1107\to1119\). This tells us which extra reader is required: a nonuniform contact must split this length mode, rather than just placing the entire strong core in a bigger uniform block.

## 4. Forced overlaps and a graded Busch inequality

Let two induced strong subtournaments \(A,B\) cover \(T\) and meet at the single vertex \(v\). Let \(r_A,r_B\) be the largest numbers of \(v\)-triangles in the two subtournaments, disjoint off \(v\) on each side. Every pair of matched petals, one from each side, forces a mixed directed triangle using vertices from both exclusive sides. To see this write the petals \(v\to x\to y\to v\) and \(v\to u\to w\to v\). If there is no mixed triangle through \(v\), one must have \(w\to x\) and \(y\to u\). The cycle \(x\to y\to u\to w\to x\) then has a diagonal giving a mixed triangle. Different petal pairs supply distinct triangles, since a mixed triangle names its petal on each side. Hence
\[
 c_3(T)-c_3(A)-c_3(B)\ge r_A r_B .
\]
The bound can be attained for every pair of positive petal numbers: take the sides with exactly those numbers of in- and out-neighbors of \(v\), link them in petals, and orient all exclusive cross arcs from \(A\) to \(B\). Then precisely the out-neighbor of \(v\) in \(A\) and in-neighbor in \(B\) determine a mixed triangle.

Busch's path merge also preserves information before evaluating at one slot. Write \(P_q(T)/q\) in the binomial basis \(\binom{q-1}{j}\), fixing the slot of \(v\) and recording the \(j\) nonempty other slots. For every \(j\), choose two covers on \(A\) and \(B\) whose sets of occupied slots have union all chosen slots, sharing the specified slot of \(v\). Merge the two directed paths in each slot by the order-preserving merge, merging the parts before and after \(v\) separately in its slot. The restrictions recover the input covers as subsequences. This is an injection coefficient by coefficient, so
\[
 P_q(T)/q-(P_q(A)/q)(P_q(B)/q)
\]
has nonnegative coefficients in that binomial basis. The highest potential excess coefficient is at degree \(n-3\), where its leading monomial coefficient is \(2(c_3(T)-c_3(A)-c_3(B))\). In particular the difference dominates \(2r_A r_B (q-1)_{n-3}\) at every positive integer \(q\), where the falling factorial is zero when there are too few slots. This does **not** imply a positive one-slot gap: two triangles sharing \(v\) with uniform exclusive cross arcs give \(H(T)=9=3\cdot3\) despite a forced mixed triangle. Their normalized slot difference is \(2(q^2-1)\). This separates mandatory cycle-size growth from the very different task of forcing one exact unmarked count.

More generally, deleting a vertex gives the exact positive ledger
\[
 H(T)-H(T-v)=2\sum_{\substack{C\ni v\\ |C|\text{ odd}}}H(T-V(C)),\qquad H(\varnothing)=1 .
\]
For strong \(T\), [Moon's vertex-pancyclic theorem](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/cycles-of-each-length-in-regular-tournaments/743EC70B8964AAC5777C2E3142944FEF) supplies at least one summand at every available odd length. An induced strong addition thus cannot in general replace the needed same-size +2 step: it jumps by at least \(2\lfloor(n-1)/2\rfloor\).

The new route focuses on interval support of the longest cycle totals conditioned on a realizable short packing profile, instead of supposing arbitrary unions of degree-two cycles admit a completion without additional cycles. The fixed-size band shows that this support can be genuinely consecutive even when simpler flips cannot traverse it. No lower bound on these conditioned interval widths across all orders is proved here.

Run [the replay](replay.js) to check the first exact strong size range, all marked long-cycle witnesses, the three-switch walk and absence of an at-most-two-switch walk in that chart, and the overlap base case.
