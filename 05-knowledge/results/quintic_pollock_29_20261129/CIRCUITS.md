# A six-step square circuit, a tetrahedral displacement, and the first spanning coverage

Write \(Q_n\) for the square-sum graph on \(1,\ldots,n\). An edge of root \(k\) has endpoint sum \(k^2\). A circuit records the parity \(z_k\) of the number of edges of each root. The [inherited circuit theorem](../square_sum_fano_moore_trades_20261129/README.md) reaches all 32 rules on eleven labeled sites by individual simple circuits at 29. Its unique necklace at 32 has mask zero. The unused information in its reflection description is the integer displacement of the same word after replacing the squares by a different sequence.

## Every new root enters the circuit space through a hexagon

**PROVED.** For every \(n\ge29\) set \(R=\lfloor\sqrt{2n-1}\rfloor\). The closed-walk mask space on the \(R-1\) roots \(2,\ldots,R\) has dimension \(R-2\) and is exactly
\[
  \left\{z:\sum_{k\ \mathrm{odd}}z_k=0\right\}.
\]
The bound follows from the even–odd vertex cut. For the matching lower bound, the five-dimensional base at 29 is inherited. Each subsequent root \(k\) first occurs when \(n=x=\lfloor k^2/2\rfloor+1\), when a single edge has that root. Already at its birth it belongs to the following simple hexagon, valid for every \(k\ge6\).

Put \(y=k^2-x\), \(a=2k-1\), \(b=4k-8\). The cyclic order is
\[
 x,\ y,\ x-a,\ y-b,\ x-b,\ y-a.
\]
The three pairs \(\{x,y\},\{x-a,y-a\},\{x-b,y-b\}\) are disjoint in \([1,x]\). Indeed \(1\le x-y\le2\), \(a>2\), \(b-a>2\), and \(y-b\ge1\) from \(k=6\) onwards. The roots around the circuit are
\[
    k,\quad k-1,\quad k-3,\quad k-4,\quad k-3,\quad k-1 .
\]
Only \(e_k+e_{k-4}\) survives in the parity vector. It has a one in the new coordinate and so is independent of the entire preceding space. Between births the graph contains its predecessors. It is connected from order 29 onwards: the inherited spanning path at 29 supplies a base, and any newly added integer \(m\ge30\) has a smaller positive neighbor from the least square strictly greater than \(m\), which is less than \(2m\). Thus a sum of circuit masks is also the signature of a single closed walk, by traveling to each circuit and retracing the access path. In particular the number of states doubles at 33, 41, 51, 61 and every subsequent birth. At 61 the new coordinate is exactly \(e_{11}+e_7\).

**PROVED with a finite-exact first occurrence.** For every \(n\ge52\), simple hexagon masks span a subspace of codimension two inside the closed-walk mask space. The quotient is a Klein four group. Two independent measurements of it are
\[
 \left(\text{length}\bmod2,\quad \sum_{k\equiv2\ (4)}z_k\right).
\]

For a hexagon the three squared roots in alternating positions sum to the same integer as the other three: both sums equal the sum of its six vertices. Reduction modulo four makes the numbers of odd roots on the two sides congruent modulo four. They lie between zero and three, so they agree as integers. Reducing modulo eight now forces the two counts of roots congruent to two modulo four to have the same parity. Both displayed measurements therefore vanish. The canonical masks \(e_k+e_{k-4}\), \(6\le k\le R\), form a basis for the kernel of the four separate root-residue-class parities. At 52 there is also the hexagon
\[
 (1,3,13,12,52,48),\qquad (2,4,5,8,10,7)\quad\text{in roots}.
\]
It pairs one odd root in residue class one with one in class three. The three linear constraints (length parity, odd-root parity, and parity in class two) leave precisely that additional dimension beyond the canonical masks. The two quotient measurements are independent on the full space; for example the masks \(e_2\) and \(e_4\) give distinct nonzero measurements. Exhausting all simple hexagons in \(Q_{52}\), tracking their largest vertex, makes 52 the *first* size for the additional dimension. In particular short cycles capture all individual same-class transfers at the earliest possible square threshold and eventually miss exactly two binary measurements of unrestricted closed walks.

### A single hexagon detects exactly 28 orientation rules over all orders

**PROVED with finite-exact input.** Project to bits for roots two through six, as in the original map. Across *all* square-sum graphs, a single simple six-cycle attains exactly 28 of the 32 rules. The missing masks are **15,27,30,31**, in the same bit convention as below. The last reachable mask is 7. Its first witness, at size **181**, is the hexagon \(1,3,6,75,181,15\) with roots \(2,3,9,16,14,4\).

Every mask of weight at least four requires at least four edges of sum at most 36, so every endpoint of those edges is at most 35. A six-cycle has at most two other edges; hence any larger vertex must lie between two distinct vertices at most 35. The sums of those two incident edges are distinct squares whose difference is at most 34. If the larger root is \(r\), this difference is at least \(2r-1\); thus \(r\le17\). The larger vertex is at most 288. Exhausting simple hexagons in \(Q_{289}\) therefore decides the four exclusions for every order. All other masks have explicit witnesses in the same graph. Every nonzero projected mask contains an endpoint at most 35, so enumeration by least vertex up to 35 also gives the sharp first size of each nonzero mask.

Taking tournament isomorphism classes gives a different sharp threshold. With the Paley rule as origin, the square multiplier 3 cyclically permutes the five bit positions by multiplication on the difference pairs \(\{d,-d\}\), and negation complements the bits. These are the [four known circulant classes](../elliptic_point_tournaments_4_10_11_20261129/README.md). Their individual first orders on hexagons are **19,23,25,52**, with respective witness masks **17,0,2,13**. Their eleven-site Hamiltonian path counts are respectively 92,411, 95,095, 93,027 and 93,467. The realization at order 25 has forward steps 1 through 5. In particular the very same circuit that first crosses the two odd root residue classes at 52 gives the last missing tournament isomorphism class. The four forbidden labeled masks account for only two unmarked classes.

By comparison, sums of simple hexagon signatures already give all 32 projected rules at **51**. Before that size the root set ends at nine or lower, and every hexagon has zero parity in each of the four residue classes, by the sharp first exceptional size 52 above. Their span therefore has dimension at most four. At 51 the five canonical hexagons for roots six through ten project respectively to \(e_2+e_6,e_3,e_4,e_5,e_6\), a basis. Every newly born canonical generator from root eleven onwards projects to zero. This distinguishes the information in one physical six-cycle, in combinations of six-cycles, and in simple circuits of unrestricted length.

## The same six reflections on Pollock's summands

**PROVED.** For an integer-valued sequence \(f\) use the reflection \(t\mapsto f(j)-t\) at letter \(j\). Let \(L\) denote the backward shift in \(j\). The six-letter word above ends at
\[
 t-(1-L)^3(1+L)f(k).
\]
Quadratic heights give zero displacement. The tetrahedral numbers \(T_k=\binom{k+2}{3}\) of Pollock's conjecture satisfy \((1-L)^3T_k=1\), so exactly the same word ends at \(t-2\) for every \(k\ge4\). Reversing it gives \(+2\). The steps can be taken on the positive integers with distinct successive endpoints for every sufficiently large \(k\): start at \(t=\lfloor T_k/3\rfloor\); the even positions are \(T_k/3+O(k^2)\) and the odd positions \(2T_k/3+O(k^2)\). This is an actual walk in the graph whose edge sums are tetrahedral. Its displacement counts position on the integer line. Pollock's additive basis question and a prescribed change of tournament path count require further information.

**The lengths six and eight are sharp.** Consider any translated template with an even number of letters \(k-d_j\), fixed integral offsets \(d_j\), which closes for square heights for all sufficiently large \(k\). The two alternating multisets of offsets have equal first and second moments by expanding the squares as polynomials in \(k\). With two or fewer entries on each side, these moments and cardinality determine the multiset, so every height sequence has zero displacement.

With three entries per side the tetrahedral displacement is always even. Fix \(k\) and use the two triples of actual indices. Their sums and squared sums agree. Modulo four the squared sums show the two numbers of odd indices agree exactly. Modulo eight they give equal parities for the counts of indices congruent to two modulo four. Now use the sums modulo four: an index is its odd indicator plus twice the indicator of classes two or three, modulo four. Thus the counts of threes also have the same parity, and so do the counts of ones. But \(T_j\) is odd exactly for \(j=1\bmod4\), by its product formula or Lucas parity. This proves sharp minimum nonzero displacement two at six letters. With four entries per side the operator \((1-L)^3\) uses the positive offsets \(0,2,2,2\) and the negative offsets \(1,1,1,3\). Interleave them. This eight-step square-closing template has tetrahedral displacement of absolute value one. The minimality statement concerns identities valid under arbitrary integer translation of the indices; an isolated numerical equality need not persist under translation.

## Which circuits see all eleven-site orientation rules when they must span?

**FINITE-EXACT.** Retain the inherited projection to the five bits \(z_2,\ldots,z_6\), which toggle the five opposite difference pairs on \(\mathbf F_{11}\). At larger orders all higher bits are discarded by this projection. The first size admitting every one of the 32 rules by *Hamiltonian* circuits is **41**. Every rule can already be witnessed on a Hamiltonian circuit through the same edge \(8\text{–}41\). Counts below identify necklaces up to reversal and rotation.

| \(n\) | Necklaces | Full masks | Projected rules |
|---:|---:|---:|---:|
| 29–31 | 0 | 0 | 0 |
| 32 | 1 | 1 | 1 |
| 33 | 1 | 1 | 1 |
| 34 | 11 | 7 | 7 |
| 35 | 57 | 16 | 16 |
| 36 | 31 | 12 | 12 |
| 37 | 20 | 13 | 13 |
| 38 | 25 | 8 | 8 |
| 39 | 50 | 14 | 14 |
| 40 | 64 | 21 | 21 |
| 41 | 464 | 54 | 32 |
| 42 | 1,062 | 62 | 32 |
| 43 | 4,337 | 64 | 32 |

For an open spanning path we can drop the closing edge, which changes the threshold. With both endpoints free, the first full order is **31** (349 paths up to reversal). With one endpoint fixed in advance and the other free, it is **34**. The largest number of rules attainable from one initial vertex is 28 at 31, 29 at 32, and 31 at 33. Exactly 20 of the 34 starts at the next size attain them all. Prescribing *both* endpoints first becomes possible at 41. There are 235 universal unordered pairs at 41, including (1,22), among 219,968 paths up to reversal. The best pair at 40 gives 31 rules. These exhaustions add one neutral vertex adjacent to all original vertices, then delete it from each spanning necklace, yielding its two incident neighbors as the endpoints.

The drop from 16 projected rules at 35 to eight at 38 illustrates why the earlier simple-circuit inclusion does not extend directly to spanning circuits. The two requirements at order \(n\) are the even–odd cut and \(\sum_k z_k=n\bmod2\). At sizes 41–43 there are eight active roots. These two independent equations leave 64 possible masks. At 41 exactly 22 projected rules have both possible lifts; at 42 exactly 30 do; at 43 **all 32** have both. In particular a spanning circuit at 43 can independently prescribe the old orientation rule and the parity of occurrences of root nine. Given these six bits, the two equations determine the remaining root-seven and root-eight parities.

The sharp 41 threshold has a local explanation. Delete site 41 from a necklace to get a spanning path of \(Q_{40}\) with both endpoints among \(8,23,40\). Conversely any such path closes at 41; its projected mask is unchanged, since both inserted edges use roots seven or larger. The three possible endpoint pairs yield

| Endpoints | Paths, up to reversal | Distinct projected masks | Masks unique to this pair |
|---|---:|---:|---|
| 8,23 | 114 | 24 | 19,23 |
| 8,40 | 248 | 29 | 21,27,31 |
| 23,40 | 102 | 21 | none |

Here mask numbers give bit \(k-2\) to root \(k\). The first two rows alone cover all 32 masks. This proves a stronger statement one order earlier: **fix the starting point 8 in \(Q_{40}\), choose the other endpoint from \(\{23,40\}\), and spanning paths already give every rule**. Which of the two endpoints is available depends on the desired rule.

Run `python3 -B circuits_masks.py` in this directory. Add `--fixed-ports` for the longer fixed-pair enumeration through 41. The necklace DFS fixes a vertex of minimum degree and one orientation per tour. Each unused vertex must retain two available neighbors; if such a vertex has exactly two, both its incident edges are forced in any completion. A second search enumerates simple six-cycles by their smallest vertex and one direction, independently of the necklace search. The [prior thresholds and the mapping convention](../square_sum_fano_moore_trades_20261129/README.md) supply the finite base for the all-order rank theorem.
