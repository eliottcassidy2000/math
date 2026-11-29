# Three ways to read 24, and why the 11 bridge must keep its label

**Proved / finite-exact.** The two Monster five-cycles live in different graphs. Removing the single factor 11 does not change the valuation map on \(4,2,5,3,7,13\); the missing datum there is the central factor 2. In the class-sensitive ATLAS graph, 11 is the unique distinct-order completion of a marked pentagon if 5 is excluded. The old \(p^2qr\) arithmetic gives an exact ten-vertex model with local degrees \(2,3,4\), but no canonical pentagon after complement, and no rank bound.

## 1. Two cycles and three different meanings of 24

Put \(R=|M|/|B|\) and \(I=[M:C_M(2A)]=R/2\). In the [Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) and [Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) ATLAS orders the core valuations of \(I\) at \(2,3,5,7,11,13\) are \((4,7,3,4,1,2)\). Four more units come from \(29,41,59,71\). Consequently
\[
                       \Omega(I/11)=24,\quad \Omega(I)=25,\quad\Omega(R)=26 .
\]
Here \(\Omega\) counts prime factors with multiplicity. This is the [earlier 105 count](../monster_105_anchor_boundary_20261129/README.md), with the difference between the true centralizer index and the bare order quotient retained.

### The valuation graph

The [earlier valuation clock](../quasirandom_arithmetic_structure_20261029/README.md) uses \(e_R(b)=\max\{j:b^j\mid R\}\) on the base labels. It gives
\[
             4\to2\to5\to3\to7\to4,\qquad 13\to2 .
\]
At \(I\), \(4\to2\to4\), and the other labels feed the two-cycle. Removing 11 from either integer does not change any of these arrows: none of the six base labels has an 11 factor. Admitting 11 as a separate base just adds \(11\to1\), an exit, not a \(4\)-to-\(13\) step.

There is an exact sensitivity statement. Holding the other valuations fixed and letting \(a\) be the exponent of 2, the only moving arrows are \(4\to\lfloor a/2\rfloor\) and \(2\to a\). Any five-cycle in this alphabet must contain 2: excluding 2 eliminates 13 and leaves at most the four vertices \(4,5,3,7\); 11 always exits. If \(a=5\) the standard five-cycle appears. The only other non-exiting options for \(a\) are \(2,3,4,7,11,13\), which yield at most three vertices in a cycle through 2. Therefore **only \(a=5\)** gives a five-cycle. The factor 2 going from the centralizer index to the bare order ratio is what changes that clock. The repo's [five-corridor Chan–Pak clock](../chanpak_mrb_leech_clock_20261114/README.md) uses the same named labels, but it is a third set of transfer operations and is not implied by the valuation result.

### The conjugacy-class graph

Use the ATLAS coprime commuting-class definition from the earlier 105 work. Fix the ordered boundary \(4A,2A,13A,3C\). Its visible path is \(4A-3C-13A-2A\). To close it with a new vertex, the exact adjacency vector to that ordered boundary must be **1100**. Among the Monster classes of orders \(2,3,4,5,7,11,13\) outside that boundary, the replay finds:

| Candidate | Adjacency to \(4A,2A,13A,3C\) | What happens |
| --- | --- | --- |
| \(5A\) | 1100 | distinct-order completion |
| \(11A\) | 1100 | distinct-order completion |
| \(3B\) | 1100 | completes a class pentagon, but repeats order 3 |
| \(7A\) | 1101 | has the extra chord to \(3C\) |
| \(5B\) | 1101 | same extra-chord obstruction |

Thus **exclude order 5 and insist on five distinct orders**, and \(11A\) is genuinely necessary for this marked boundary in the stated alphabet. Its three-edge branch is \(4A-11A-2A-13A\), the unique induced three-edge route through \(11A\) in the alphabet. The other candidate after \(11A\), namely \(3A\), creates a chord to \(4A\). There is **no** direct \(11A-13A\) edge. The direct order-52 witness \(52A\) instead joins \(4B\) to \(13A\). Without excluding order 5, the \(5A\) completion refutes “only 11”. These are class-level pairwise witnesses, not a claim that one can choose simultaneous representatives for all five edges.

A genuine group-theoretic 24 is separate: the \(2B\) centralizer has shape \(2_+^{1+24}\cdot Co_1\), whose extraspecial normal subgroup modulo its center is a 24-dimensional binary space with nondegenerate commutator form. In contrast \(2A\) has centralizer \(2.B\), with the multiplicity count above. See the [Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) and [Seysen's construction](https://doi.org/10.1016/j.jaca.2024.100012). Neither 24 should be identified with the [24 observed bits in a tournament overlap](../tournament_24bit_overlap_and_pfaffian_recursion_20261129/README.md): in one case count independent observations, in another dimension comes with a commutator pairing, and in the valuation case count prime occurrences.

## 2. The ten proper divisors and the real \(2,3,4\) thresholds

The inherited [divisor classification](../arithmetic_braids_20260917_divisors.md) uses \(F\) for proper nontrivial divisors, \(U\) for prime divisors among them, and \(S\) for squarefree proper nontrivial divisors. Its three solutions \(p,p^3,p^2qr\) give \((F,S,U)=(0,0,0),(2,1,1),(10,7,3)\). The last \(7+3\) is a count, not a disjoint union of squarefree divisors and primes. Rather, the three nonsquarefree proper divisors are canonically labeled by squared-prime occurrences \(p^2,p^2q,p^2r\).

**A new graph reading of the ten.** At \(N=p^2qr\), grade by \(\Omega(d)\); the full divisor-box polynomial is
\[
                (1+x+x^2)(1+x)^2=1+3x+4x^2+3x^3+x^4.
\]
Delete the bottom and top to get \(3+4+3\). In the proper-divisor cover graph (an edge adds one prime factor), the exact degrees are **2, 3, 4**, but the multiplicities are **4, 4, 2**. Concretely \(q,r,p^2q,p^2r\) have degree 2; \(p,pqr,p^2,qr\) have degree 3; \(pq,pr\) have degree 4. The two central pairs are resolved by direction: \(p^2,qr\) have respectively \((\mathrm{in},\mathrm{out})=(1,2),(2,1)\); \(pq,pr\) both have \((2,2)\). The total multiplicity four is necessary to see this difference.

Complement \(d\mapsto N/d\) pairs the ten into five vertices. It preserves rank parity, and the quotient cover graph is **\(K_{3,2}\)**, not a pentagon: all three rank-one/rank-three folded vertices meet both middle pairs. There are two preimage edges at five of the joins and four at \([p]-[pq]\). In particular a five-cycle would require a same-part join, and to be an *induced* pentagon on those five vertices would also have to remove two existing cross joins. There are 12 maximal divisor chains (the orderings of \(p,p,q,r\)); labeling the two copies separately gives \(4!=24\) flags. This gives a literal two-to-one \(24\to12\) fold here, independent of both Monster meanings of 24.

### Why the two symmetries cannot be imposed at once

The [prior order-three alphabet chart](../duck_primes_20260925.md) deliberately forgets the divisor edges. At \(N=60\) its rotation is \(R_3=(2\,3\,5)(6\,15\,10)(4\,12\,20)\), fixing 30. Let \(C(d)=60/d\). **Together they generate \(S_{10}\)** on the ten divisors. Indeed \(R_3 C\) has cycle type \(7,2,1\), so its seventh power is a transposition. The generated group is transitive (the orbits of the displayed \(R_3\) cycles meet under \(C\)). A nontrivial invariant block system must have blocks of size 2 or 5. A 7-cycle fixes every block setwise because there are fewer than seven blocks, and then cannot act nontrivially inside either block size. Thus the action is primitive. Form the graph of the transpositions obtained by conjugating the one transposition; its components are invariant blocks, so it is connected. Edge transpositions along a connected graph generate the full symmetric group. This works for any \(p^2qr\) by transporting the chart. The replay checks all 45 conjugate pairs directly.

Thus a partition invariant under *both* actions is trivial. Grading the ten or remembering which gap was folded is essential. In particular this order-three operation cannot be used as though it were a symmetry of the rank-layer graph or of its five-node quotient.

## 3. What survives on the two 9s and the ten tournament flags

The [torsion partition](../torsion_thresholds_square_sum_20261129/README.md) gave the \(13,9,9\) match. A sharper distinction is directional. The size-five 9s are rigid and each has one Hamiltonian cycle, hence exactly five closed frames. Each has **one blue arrival**: \(9_a\) from 11, \(9_b\) from the transitive class. In [open-to-closed orientation](../metagraph_directed_triads_20261129/ALL_EVEN.md), their complete directed degree profiles are therefore:

| Node | Blue in | Compressed black in | Blue out | Compressed black out |
| --- | ---: | ---: | ---: | ---: |
| \(9_a\) | 1 | 2 | 0 | 2 |
| \(9_b\) | 1 | 2 | 2 | 1 |

The split **one vs. three blue tilings**, analogous to one vs. three prime-order subgroups of \(C_3\) and \(C_2\times C_2\), is invisible to arrivals; it lives on exits. Folding the two 9s by their equal scalar counts would erase the difference. That is parallel to why the two vertices obtained after folding the middle divisor rank cannot simply be replaced by one scalar “rank two.”

The ten small tournament **flag orbits** retain the previously verified \(4+3+3\) split, and the ten arithmetic vertices have \(3+4+3\) ranks. This common size histogram does not preserve the cover graph or match maximum ranks. The \(2,3,4\) above are certified local *degrees on the arithmetic graph*, not maxima for elliptic curves or for a family of tournaments. In the [PPVW table](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf#page=22) the ten torsion groups still have heuristic thresholds \(5,3,2\), and record examples do not supply any absolute upper bound. A proposed tournament \(2,3,4\) threshold needs its own extremized quantity and an all-size argument. The concrete next search is to retain separate arrival and exit counts or arc labels, rather than asking the scalar layer sizes to determine adjacency.

Replay with **python3 -B replay.py**. The ATLAS table is read from the prior 105 replay; assertions distinguish the local marked pentagon test from the exponent-box and permutation computations.
