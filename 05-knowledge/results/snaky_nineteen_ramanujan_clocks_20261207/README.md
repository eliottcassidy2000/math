# Six stones, nineteen forks, and two return clocks on Ramanujan's omitted host

This extends the [six-stone Snaky census](../snaky_ordered_words_and_fork_cards_20261207/README.md). The old numbers are not being identified by coincidence: we specify which object is a graph, a group action, a transfer mode, a divisor address, or a clock. The [Snaky race](https://bigospeedrun.com/other/snaky) concerns a strategy from the empty board; the graph here is an edit graph of already-placed local templates, not legal game evolution.

## 1. The 19 fork shapes have a native wiring

Take an **unordered** pair of Snaky placements sharing four cells. Retain their common four and view each of the two leftover pairs as a binary choice of the stone placed. This gives a two-dimensional square of local options. Its edges flip one of these choices, replacing a stone while retaining the generating pair. Project to the geometric type of the resulting six-stone Maker set. This yields the **witness-preserving tail-edit graph**; it is not the graph of all one-stone replacement relations between shapes.

Eight aligned partners of a fixed first placement gave seven distinct projected squares (one context is replayed in the opposite order). Six identify opposite corners and become paths on three vertices; the seventh remains a genuine four-cycle. The unique four-threat staircase is the *only* vertex shared between different projected contexts, and belongs to four of them. Consequently the count is

    6·3 + 4 − 3 = 19.

Its component is a four-cycle based at the staircase, two leaf edges at it, and two paths of length two attached there. The other three components are disjoint three-vertex paths. Hence the exact component inventory is 10+3+3+3, and the four-threat staircase has six edit neighbors. In the script's lexicographic canonical order, the seven context squares have labels
    (13,14,14,19), (9,7,7,12), (11,9,9,6), (15,10,10,9),
    (3,4,4,17), (8,18,18,16), (1,2,5,9).
The tuple order is (00,01,10,11); it is not a proposed linear ranking. The full edge verification is included. This is why there are 19 here, independently of any arithmetic 19.

## 2. A new 19 → 6 → 3 reduction, and its 90-beat return

Let A be the adjacency matrix of this graph. From the staircase, the indistinguishable pairs in its component are the two inner vertices of the square, the two single leaves, the two near vertices of the long arms, and the two ends of those arms. The staircase and the opposite corner of the square are singletons. This gives a six-state equitable linear quotient. Since the graph is bipartite, the squared transfer on the staircase, opposite corner, and a common long-arm endpoint coordinate is
    M = [[6,2,2],[2,2,0],[1,0,1]].
Indeed if (r,d,v) are those three values and (b,s,u) the square, short and long neighbors, one round maps to (r+d,r,r+v) on the latter shore, and the reverse round uses (2b+2s+2u,2b,u) on the first shore.

Thus the generating function for closed edit walks of length 2k at the staircase is
    Σ_k (A^(2k))_(root,root) z^k = (1−2z)(1−z)/(1−9z+14z²−4z³).
The initial terms are 1,6,42,298,2118. Numerator and denominator are coprime (evaluate at 1 and 1/2), so the minimal recurrence order is exactly three under two-step sampling and six for the original series with odd terms zero. Together with the new graph this gives a literal **19 fork types → 6 one-step modes → 3 two-step modes**. The [prior king-strip 19→5→3](../five_stress_connection_atlas_20261112/PAPERS.md) is an exact analogy about which observer keeps which modes, not the same operator. The [signed 14/42 chain](../signed_children_14_42_poset_20261207/README.md) has a different 42: ours counts four-step closed walks, not a path count or a prime factor. The visible six versus three is proved by a reduced rational generating function, not a fitted recurrence.

Here is a direct bridge to an arithmetic *clock*, without relabeling all forks as residues. The cubic is f(X)=X³−9X²+14X−4 with discriminant 1876=4·7·67. At 19,
    f(X)=(X−17)((X+4)²+1) mod 19.
The quadratic is irreducible since −1 is a nonsquare. Write i²=−1 and α=−4+i. The rational root 17 has order 9. Direct multiplication gives α^18=2+15i, α^30=7, α^45=−1, and α^90=1, so α has order 90. The conjugate has the same order. The numerator does not lose any of these three poles (neither reciprocal 1 nor reciprocal 2 is a root), so the staircase's two-step closed-walk sequence has **least period 90 mod 19**, and the unsampled sequence with zeros at odd lengths has least period 180. This clock is an arithmetic readout of the actual graph. It is not a cyclic action on the 19 templates. Its 90 happens to equal the number of distinct Fibonacci orders on the divisors of the Ramanujan host below; equality of these scalars is not an identification of the sets.

## 3. Where six and nineteen genuinely share a group, and where they do not

The [19-site Eisenstein board](../bridge_19_20_21_symmetry_grammar_20261204/README.md) gives an exact 1+6+12 through a hexagon of radius two; the [quotient map](../moore_1596_hexagon_duality_20261205/README.md) is a+bω ↦ a+7b mod19. The residue 2 has order 18 and 8=2³ has order six. In fact ⟨8⟩={±1,±7,±11}, the image of the six Eisenstein units. Multiplication by 8 decomposes the eighteen nonzero addresses into three six-cycles: the inner ring and the two six-point types of the outer ring. This is a true 1+6+6+6 action (the radius-two patch and quotient go together). The Snaky staircase and its six neighbors resemble the center and first ring, but their allowed permutations are independent swaps of **three structurally different pairs**, not a transitive rotation on six neighbors. In fact the abstract component has automorphism group C2³, and the whole edit graph has order 8·2³·6=384, by exchanging the three detached paths and optionally reversing each. Thus no order-19 automorphism acts on this native graph. This is a sharp obstruction to transferring the [conditional Moore branch compression](../moore_1596_hexagon_duality_20261205/README.md) itself. That work needs an actual order-19 action on 57 branches before passing to 84 representatives of 1596 branch-pair tables.

A smaller analogy does survive exactly. On the six staircase neighbors, exchange the two short leaves and exchange the two long-arm neighbors with their tails, fixing the two square neighbors. Distinguish one square neighbor and remove it from this readout. The resulting five-label permutation has type **1+2+2**, exactly the [golden quintic at 19](../nineteen_ramanujan_omission_golden_quintic_20261204/README.md), whose factorization is (X−7)(X²+10X+4)(X²+16X+13). This gives a permutation-set matching after choosing labels, not a canonical arithmetic map. It is independent of the cubic's actual 1+2 factorization above.

Other six/19 routes worth retaining separately:
- In the [six Tutte/Collatz sheet](../six_tutte_collatz_20261116/SIX.md), 13→19 is the accelerated minus step (3·13−1)/2, with prime gap six. The residue gate and the geometric overlap of four cells are unrelated constraints.
- At [the norm row D=19](../chord_pell_heegner_pi_divisor_records_20261205/README.md), the quadratic n²+n+5 has discriminant −19 and yields a half-integer-lattice π estimate. At [the Pell rail](../schanuel_ramanujan_phase_selector_20261207/README.md) the coefficients 19 and 6 occur together as 19+6√10=(3+√10)². That identity is a real quadratic unit, not the imaginary norm or a hexagon.
- In the [Paley six-vertex moment](../binary_clock_paley_mahler_20261207/README.md), six means the number of vertices of K6−P6 and 19 is a field size (M_19=−256 in the established normalization). A planar six-point motif and a six-vertex character sum both retain contact data, but there is no signed graph isomorphism to justify replacing one count by the other.
- The [square-sum and 19–20–21 atlas](../bridge_19_20_21_symmetry_grammar_20261204/README.md) treats 19 as an actual board address and separates the Paley action from the magic-hexagon labels. The local fork graph makes the same distinction between a list of objects and operations on them.

## 4. The large integer: joint clocks make a different least host

Write N=293318625600=2^6·3^4·5²·7²·11·13·17·19. Its divisor count is 5040; the [19th shared record](../nineteen_ramanujan_omission_golden_quintic_20261204/README.md) is the **number 5040 itself**, where the highly composite and superabundant host lists first separate immediately afterwards. Thus 19 is both an index in that result and the final prime factor of N, by different mechanisms. Ramanujan missed N in the original record list ([historical source](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/LegacyRamanujan2013Text.pdf)); the [phase theorem](../prime19_record_phase_20261205/README.md) proves a true integer record can be invisible to every linear size-price, not that such a heuristic caused the omission. The [golden-norm variant](../golden_quintic_five_norm_record_20261204/README.md) kills 11 and replaces it by 23 to retain 5040 allowed norm divisors; the [inverse-divisor calculation](../golden_quintic_five_norm_record_20261204/README.md#ordinary-inverse-chain-where-19-becomes-12-then-24) has a 19→12→24 exchange using the prime 67. Those are distinct address optimizations.

Now record *both* the ordinary Fibonacci period and the marked period of (32+10√10) under multiplication by 19+6√10. The archive supplied the [Fibonacci marginal](../ramanujan_omission_pisano_19_20261204/README.md) and the [marked Pell marginal](../ramanujan_pell_divisor_frontier_20261207/README.md), with 90 and 52 distinct periods. Their joint set has **302 ordered pairs**. Recover it by taking the componentwise LCM across prime-power divisors and retaining common address, not multiplying marginal histograms.

| Required full period(s) | Number of eligible divisors of N | Least divisor |
|---|---:|---:|
| Fibonacci 151200 | 32 | 1684800 = 64·81·25·13 |
| Marked Pell 37800 | 112 | 99225 = 81·25·49 |
| Both | 16 | 6350400 = 64·81·25·49 |

The factor 7 of the marked Pell period forces 49; Fibonacci by itself can substitute 13, but its full 2-power also forces 64. Both requirements force 81 and 25. At the joint minimum the remaining four primes 11,13,17,19 are optional, proving the joint multiplicity 16 directly. Locally 19 reads **18** in Fibonacci and **4** in the Pell clock. Globally it is optional in both and thus removing it halves the divisor addresses without shortening either full return. This offers a stronger analogy to Snaky than mere equality of 19s: the two preferred summaries can select different winners from the same bank, and a jointly admissible source can be larger than either marginal minimum. Likewise the 19 fork shapes cannot be reduced to counts of plans or independent port optima if the actual edits have to meet at the same named vertex.

## Replay

Run node check.js. It enumerates anchored overlaps and their marked edit graph, checks the root-return recurrence and its prime-19 period, and computes the two-clock divisor inventory by literal local iteration and CRT. No new optimal Snaky strategy, Moore graph construction, or Chan–Pak selector is claimed.
