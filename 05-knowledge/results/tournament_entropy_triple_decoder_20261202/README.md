# Recovering Hamiltonian counts from entropy probes: 27, 31, and 33

The [site-cut entropy table](../tournament_holography_exact_reentry_20261202/README.md) does not determine the Hamiltonian count. At six vertices the obstruction is very specific. It disappears with **one adaptively chosen, induced three-site entropy**, and induced triples give an all-order sufficient readout. This uses a different cut from the original table: it separates the input and output layers of a small induced state, rather than separating complete sites of the full state.

## 1. One triple entropy is one unsigned circulation bit

For an induced subtournament on a labelled triple \(C\), prepare the same binary phase state with all other sites deleted (or project those sites' \(x,y\) registers to zero). Measure entropy across the three input qubits versus the three output qubits. The phase-matrix rank formula gives
\[
                   e(C)=\mathrm{rk}_{\mathbb F_2} A[C,C].
\]
For a transitive triple this rank is 2 (upper triangular chain adjacency); for a directed triangle the matrix is a permutation matrix of rank 3. So each induced triple entropy reads membership in the cyclic-triple hypergraph. It does **not** read the direction of the cycle. This unsigned information is less than the [marked circulation form](../tournament_kahler_circulation_and_set_mapping_20261202/README.md), and is enough for scalar path measurements.

**All-order recovery theorem.** If two tournaments have the same labelled cyclic triples, then they have the same number of Hamiltonian paths and the same full vector of ordered path-cover counts. By [Boussaïri–Ille–Lopez–Thomassé, Theorem 2](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), they differ by successive inversions of intervals. An interval is a homogeneous set of vertices; inversion reverses all its internal arcs and leaves the external ones fixed. For any ordered cover, reverse every maximal visit to the inverted interval inside each path, leaving the order of visits and of paths intact. Each internal arc is then legal after inversion, and the outside contacts are unchanged by homogeneity. This is an involutive bijection between the two cover sets. Thus the cut-entropy table plus the induced triple readout determines Hamiltonian counts; for the general sufficiency theorem even the original table can be omitted.

This is a reusable recursion: extract a representative consistent with the triple bits, split into homogeneous modules where possible, and pass up ordered-cover vectors using the [returning-visit formula](../tournament_holography_exact_reentry_20261202/README.md). Conversely, local converses of modules can be forgotten in this computation. To get a representative without assuming a reconstruction algorithm, label one orientation variable per pair in increasing order; on \(i<j<k\) require the three bits for directions \(i\to j,j\to k,k\to i\) to be all equal if \(e(C)=3\), and not all equal if \(e(C)=2\). Any solution gives the correct height. This specifies an exact reconstruction procedure, not a polynomial-time algorithm. The strong-versus-prime distinction matters: a strong tournament can still contain nontrivial intervals, while an indecomposable tournament is determined by these bits up to its total converse.

## 2. Six sites: 31 cuts, only 27/33 ambiguous

The replay checks all \(2^{15}\) labelled tournaments. There are **14,542 labelled site-cut tables**, of which **120 are ambiguous for the Hamiltonian count**, and every ambiguous table has possible counts exactly \(\{27,33\}\). Each of these 120 tables has a triple, chosen as a function of the table, whose induced entropy separates its entire 27 class from its entire 33 class. Hence the worst-case additional query count at order six is exactly one. There are no ambiguous tables through order five. A lookup decoder can use the counts of cyclic triples as its auxiliary scalar instead at order six; the replay verifies that these totals separate all 120 fibres. Neither finite result is asserted at arbitrary order.

For the original counterexample the site-cut table has eight labelled realizations. The triple \(\{0,1,2\}\) has entropy 2 at 27 and 3 at 33 on the whole fibre. A six-site witness with 31 paths lies in a different table and needs no probe. The exact odd-cycle pack decompositions of three witnesses are:
\[
\begin{array}{c|l|r|r|r}
H & \text{outgoing row masks} & c_3&c_5 & \text{pairs of disjoint triangles}\\
27&(32,29,17,5,9,30)&5&6&1\\
31&(36,17,2,7,13,30)&6&7&1\\
33&(28,33,18,6,10,29)&7&9&0
\end{array}
\]
Here \(H=1+2c_3+2c_5+4\,(\text{disjoint triangle pairs})\) by the [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569). So 33 is not simply 27 with three newly added cycles: its pack profile also loses the disjoint pair. The explanation is a change in compatibility, invisible to the original ranks.

## 3. What transfers from the older occurrences

* **27, ternary depth versus hidden state.** \(27=3^3\) is the count of three directed triangles in ordered join. That realizing board has nine vertices and separates into three strong components, whereas the six-vertex witness above is strong. The same count hides two distinct recursive histories. In the [Collatz rapidity archive](../collatz_rapidity_s116n.out), 27 is a starting integer, reaches 9232, and takes 111 ordinary steps to first reach 1 (112 visited terms including the start). The transferable distinction is a coarse scalar versus an internal itinerary, not a claim that this orbit is given by the tournament.
* **31, exact binary boundaries rather than approximate heights.** There are \(2^5-1=31\) nontrivial unoriented site cuts on six sites. In the [exponent-31 perfect-number session](../chanpak_e31_physical_20261122/README.md), \(31\) instead indexes \(2^{30}(2^{31}-1)\), where the same lesson was that a marked intermediate count transmitted a unit missed by a scalar chart. The induced three-site query plays the role of a precise auxiliary readout. The numerical coincidence of bit widths does not identify these constructions.
* **33, opposing sides of the same power of two.** In the [33 cyclotomic and square-sum archive](../thirty_three_cyclotomic_archive_20261201/README.md), \(31=2^5-1\) is the order of \(\mathbb F_{32}^{\times}\), and \(33=2^5+1\) is the norm-one group order in \(\mathbb F_{1024}/\mathbb F_{32}\). Their exact square-sum connection is \(31+33=8^2\); this is the first edge of root 8 when the vertex cap reaches 33. Their finite-field role is different: the trace on the 33-group forgets inverse-pair orientation, and the same archive ties the two binary quintics to \(\mathbb Q(\sqrt{33})\) and the quadratic six-cycle. The tournament decoder likewise need not restore all orientation: it retains precisely an observable invariant under interval inversion. There is no claimed graph isomorphism between these settings.

For larger tournaments the next compression target is to identify, from a given site-cut table or a known quotient tree, which triple bits can separate its **height classes**, rather than trying to recover every arc. At six vertices this compresses a table of twenty potential triples to one query. It is not yet an all-order bound on the number of extra probes.
