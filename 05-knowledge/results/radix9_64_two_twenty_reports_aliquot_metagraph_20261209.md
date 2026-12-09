# 64 → 20 → 10: three compressions, two clocks, and one certified missing perspective

This uses the [radix-nine/Gray/digit-cube chart](decimal_998001_radix9_gray_tournament_clock_20261209.md), [tiling–line–node span](../../01-canon/theorems/THM-796-three-sorted-recursive-tiling-line-node-incidence.md), [Rule 30 six-cycle chamber](rule30_metagraph_six_cycle_probe_chamber_20261209.md), [endpoint two-row readout](tournament_two_missing_rows_second_moment_compaction_20261209.md), and [aliquot 20 signed selector](aliquot_period20_mathieu_hexads_signed_mod19_20261209.md). The radix-nine phase supplies a lossless six-bit address; none of the quotient counts below is a replacement for that address under all moves.

## 1. Two exact 20s on the same cube

Fix the path \(1\to2\to3\to4\to5\). The six named bit positions are \(13,14,15,24,25,35\). Let \(a\) flip all six, let \(r\) be path reflection (exchanges bit positions \(1,6\) and \(2,5\), fixes \(3,4\)), and let \(M(x)\) be the tournament isomorphism class modulo converse. In particular \(M(rx)=M(x)\); generally \(M(ax)\ne M(x)\).

**The report 20.** From three ordered two-bit groups read digits \(a_0,a_1,a_2\in\{0,1,2,3\}\) (do not confuse them with the involution \(a\)). The sum of cubes determines the unordered multiset by greedy decoding: \(3^3>3\cdot2^3\) and \(2^3>3\cdot1^3\). This is the 20-orbit quotient by permuting the three groups, with fiber \(1\) on four reports, \(3\) on twelve, and \(6\) on four. Complement sends every digit \(d\mapsto3-d\); no odd-size multiset of these digits is fixed, so the complement-even report has ten states with fibers \(2^2,6^6,12^2\) (notation: size to the power of its multiplicity).

**The line-boundary 20.** The other report is \(L(x)=\{M(x),M(ax)\}\), a multiset with two entries including loops. At order five this separates the orbits of \(\langle a,r\rangle\) **exactly**. The cube has 16 reflection-fixed tilings. On the 32 complement lines, eight are fixed under reflection (the blue lines): a line cannot be fixed by reflection exchanging its endpoints, since \(r\) fixes two coordinates and \(a\) flips them. Thus there are \(8+24/2=20\) Klein orbits. Direct enumeration of the unordered node pairs gives exactly 20 different pairs, one per orbit. Each blue type is a singleton line; each black type comes from exactly two reflection-related lines. On 64 tilings the fibers are therefore \(2^8,4^{12}\), different from the cube-report fibers. There are four loop lines in two loop types, all black. The actual ten merged nodes have sorted fiber sizes \(1,1,2,3,5,9,9,10,11,13\), different again. In particular the even cube-report fibers cannot reproduce the singleton transitive node. The two 20s, and the two 10s, are not related by a relabeling of output alphabet.

For an overlap test use the groups \((1,3),(2,4),(5,6)\) from the six-cycle chamber. The ordinary 20 digit reports and the ten real nodes have 49 nonempty joint labels; their bipartite incidence graph has two components. Folding those reports by complement gives 41 joint labels and **one** component. Thus only constants are simultaneously functions of the folded report and of the true ten-node label. The same connectedness holds in an exhaustive test of all signed coordinate regroupings: 15 perfect pairings, eight within-pair orders, and 64 translations. The smallest possible worst-case number of candidate tournament nodes per report is three without folding and four with folding. This is a finite optimum within that class, not a lower bound on arbitrary nonlinear codecs.

## 2. Diffusion, chronology, and phase loss give different answers

Uniform random local tile flips give cube adjacency eigenvalue \(6-2k\) at Walsh degree \(k\). Quotient by a group commuting with this adjacency keeps its invariant subspace, so both twenty-state quotients give well-defined random-flip walks. Their degree multiplicities are:
   
| Walsh degree | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| ordinary digit report | 1 | 2 | 4 | 6 | 4 | 2 | 1 |
| complement-even digit report | 1 | 0 | 4 | 0 | 4 | 0 | 1 |
| actual line-boundary report | 1 | 0 | 9 | 0 | 9 | 0 | 1 |

For the digit report, symmetrize three copies of the two-bit Walsh basis with weights \(0,1,1,2\). Unordered degree-weighted triples give the first row. The complement keeps even Walsh degree. For the line boundary, complement again keeps even degree, and reflection averages the \(\binom6k\) subsets with the counts of fixed subsets, with generating polynomial \((1+z^2)^2(1+z)^2\). Thus the two size-20 diffusion graphs have different spectra, not just different coordinate conventions. This also explains a difference in "second moment": the degree-two sector has sizes 4 versus 9.

The actual ten-node partition is **not** a state space for the uniform single-tile-flip Markov chain. To reproduce the failure, use bit 0 for 13, bit 1 for 14, etc.; bit 1 in a slot means its arrow goes from lower to higher index. Name each merged node by the least ten-bit upper-triangle encoding over all relabelings and converses, first lexicographic pair in the high bit. Masks \(0,3\) have the same label 66. Their neighboring label multisets are respectively
\[
 (64,64,72,81,81,81),\qquad (8,64,64,81,81,81).
\]
One simultaneous Markov refinement (old label plus multiset of neighbor labels) gives **40** labels, exactly the reflection orbits on the 64 tilings, and then stabilizes. This is the minimum exact refinement of the ten-node report for uniform single flips: any partition refining the names with well-defined neighbor probabilities must separate distinct first profiles; the 40 reflection classes suffice by symmetry. Complement alone produces a different refinement (38 states).

### New finite frontier: does exact repair always recover the reflection orbit?

I also computed the entire local-response refinement at orders 6 and 7, without using approximate tournament hash keys. Enumerate each new unseen representative by its directed Hamilton paths: each path gives another mask of the same node, and reversing the path in the converse gives its reflected mask. This labels precisely the merged-node fiber. Refine by the previous state together with the sorted list of all its one-bit neighbor states.

| Order | Initial merged nodes | After one refinement | After two refinements | Reflection orbits |
|---|---:|---:|---:|---:|
| 5 | 10 | 40 | 40 | 40 |
| 6 | 34 | 512 | 544 | 544 |
| 7 | 272 | 16154 | 16640 | 16640 |

Each last column is independently computed by Burnside from the fixed-path bit reflection. Since reflection preserves the input labels and adjacency, it can never be separated by this process. The equal counts certify that **every exact single-flip Markov refinement through order seven has to preserve the whole reflection orbit**, not just a marginal statistic. Whether this persists at all larger orders is an open target of this note; a genuinely indistinguishable pair not related by reflection would refute it.

**The failure persists in all orders \(n\ge5\).** At order six the same exact test already fails for masks 1 and 3: their common canonical node is 1026, and the respective lists are
\[
 (1024,1026,1032,1032,1041,1043,1105,1105,1154,1157),\quad
 (1024,1026,1026,1032,1041,1043,1105,1105,1154,1157).
\]
Now pad either witness with a true source and sink at the ends of the path. A single free flip touching the source destroys the source, and no replacement source appears: the only candidate is the opposite endpoint of the flipped edge, and it still has its fixed predecessor edge incoming (the adjacent path edge is not free). The sink statement is dual. Hence among all single-flip neighbors, the ones still having **both** endpoints are exactly the interior flips. Deleting those endpoints recovers the old node labels injectively, including after merging converse. The discrepancy of these neighbors survives padding. Orders 5 and 6 generate every larger order by \(+2\).

**A very different dynamical test is time.** The [radix-nine clock](decimal_998001_radix9_gray_tournament_clock_20261209.md) is one cyclic orbit of length 64 and has an antipodal Gray realization with \(x(t+32)=a x(t)\). A deterministic quotient of a single cyclic clock is another cyclic clock of period dividing 64, so neither 20 nor 10 can itself be the exact one-step time quotient. That does not preclude ordered windows identifying the phase. For the archived recursive Gray path (choose the first differing bit to split, and flip the first remaining bit to form the bridge), exact cyclic window enumeration gives:

| report | least visible period | distinct windows of length 1,2,… until that period is separated |
|---|---:|---|
| actual merged node | 64 | 10,33,55,59,62,63,64 |
| ordinary digit cubes | 64 | 20,52,64 |
| complement-even digit cubes | 32 | 10,23,30,31,32 |
| actual line boundary | 32 | 20,30,32 |

So the genuine node names need a seven-symbol window on this schedule, whereas the raw radix-nine address needs two digits; the fixed-point-free fold loses exactly the half-turn here and no finite future window can recover it. These lengths are for the indicated schedule, not optima over all Gray cycles. Uniform random flips and chronological successor are different tests.

## 3. Aliquot 20: signed clocks agree locally and fail to synchronize globally

On the old aliquot rail, \(s(20)/2=11\) and \(\sigma(20)-1=41\). Doubling has orders ten and twenty at those primes; the \(2^{10}\) phase is \(+1\bmod11\) but \(-1\bmod41\), giving the actual signed half-period. The [exact return check](aliquot_20p_exact_return_search_20261209/README.md) matters: \(220=20\cdot11\) returns via 284 while \(820=20\cdot41\) does not. Clock parity is not a prediction of aliquot return.

Place the 64-tick radix orbit and the 20-tick \(2\bmod41\) orbit in a common clock with the same step. A common cyclic factor has order dividing \(\gcd(64,20)=4\). In that order-four factor the radix half-turn (32) is zero and the aliquot half-turn (10) is two. Therefore **no faithful common cyclic quotient intertwines their nontrivial half-turns**: equality of the two half-turns would force the common quotient to have order at most two, where both are trivial. More geometrically, the simultaneous shift on \(\mathbb Z/64\times\mathbb Z/20\) has four orbits of length 320, indexed by the relative residue modulo four. One can perform the radix-only half-turn within an orbit (shift 160). Neither the aliquot-only half-turn nor the simultaneous half-turn lies within that orbit; each changes the relative residue by 2. Exactly one additional binary flag is necessary and sufficient to join the **two affected orbits** of one original synchronization class. This is a phase obstruction, not an arbitrary bijection of 20 residue classes with 20 reports.

The aliquot polynomial \(P(z)=z(1-z)^2(1-3z)\) clarifies what the common language *can* preserve. For any of these involutive screens \(a\), \(P(a)=-16\Pi_-\) isolates the antisymmetric mode. On the 20 digit reports this is a ten-dimensional space, with Walsh degrees 1,3,5 occurring in dimensions 2,6,2. It does **not** give the ten real node functions, and on the 20 line-boundary reports it is zero because the report already identifies each complement pair. The old Mathieu singleton/complement shell of twelve tilings fits inside the same packet picture, but likewise is not an identification with a whole 20-state quotient.

## Replay recipes

- For \(n=5,6\), enumerate masks on lexicographically ordered free chords of distance at least two; fix adjacent arcs forward. For each mask rank its actual tournament by the minimum over permutations and converse. Collect pair boundaries only once per complement line. Blue if the bit reflection fixes its endpoint. Compare neighbor lists by XOR with each individual coordinate bit.
- To check the regrouping optimum, iterate every matching of six slots, both orders in each pair, and every initial mask XOR. For each of the resulting 7680 charts, tabulate the set of true node labels on each digit multiset and each reflected-multiset pair. Count components by joining node labels that occur in one fiber. The explicit worst-case minima above are attained: for the ordinary report choose ordered pairs \((5,1),(2,6),(3,4)\) and mask 12; for the folded report choose \((2,1),(4,3),(5,6)\) and mask 12.
- To replay time windows, use the 32-entry bit path from 00000 to 11111, then its literal six-bit complement, without reversing its order; cyclically concatenate report symbols with separators and count distinct windows.

**Next reusable principle.** When two compressions land on the same cardinality, compare their fiber sizes, equivariance, refined neighbor lists, Walsh multiplicities, and response to a signed half-turn. An apparent match can be exact at one layer and impossible on the next. Here that approach finds not only an obstruction but the minimum 40-state repair for the desired local dynamics.
