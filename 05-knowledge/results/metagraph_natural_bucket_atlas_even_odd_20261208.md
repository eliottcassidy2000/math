# A natural-number bucket atlas for the metagraph

This extends the [earlier buckets-and-pairs framework](../../07-reflections/buckets-and-pairs-the-merged-metagraph-as-a-constraint-conjecture-multitude-kps.md), [individual reflection voltages](session166_planar_metagraph_20261103/reflection_voltages/REFLECTION_VOLTAGES.md), and [incidence rank compiler](a000568_recursive_pole_families_metagraph_rank_diagrams_20261208.md). Here the normalization concerns aggregated counts, with line identities optional.

## The single-level integer format

An ordinary class has an odd incidence bucket of size \(H/|\mathrm{Aut}|\) tilings. On folding converse, keep a fixed/paired tag: the buckets are odd/even respectively. Use one blue bucket per unordered pair of folded classes (including loops) counting literal blue lines and one black bucket counting **reflected pairs** of black lines. Dividing black counts by two is justified by the free action of reflection on black lines: the fixed outer chord cannot be its own complement. A loop still uses two incidences when computing degrees. Blue never meets a paired vertex.

Within a paired node \(P\), split its folded black-loop count \(L_P\) into \(l_P\) reflected pairs of sheet loops and \(L_P-l_P\) reflected pairs of across-sheet lines. This is a choice among \(L_P+1\) integers, invariant under renaming the sheets. Between distinct paired nodes let \(a,b\) count same-sheet and cross-sheet pairs, and store
\[
s=a+b,\qquad d=|a-b|,\qquad e\in\{0,1\}\text{ if }d>0.
\]
Here \(s\) is the visible bucket, \(d\) is a nonnegative hidden magnitude, \(e\) says which alignment wins given the chosen sheet names. The feasibility test is \(0\le d\le s,\ d\equiv s\bmod2\); reconstitute \(a,b\) as \((s\pm d)/2\) in the order indicated by the bit. A fixed–paired black bucket contributes its count to each sheet, and a fixed–fixed one contributes twice its count. This gives a complete nonnegative format when supplemented by the phase record below. Even bucket size, parity of \(s,d\), and even/odd response under reflection are different tests.

## The irreducible odd bits after aggregating parallel lines

Balanced pairs \(a=b\) have no sign, regardless of individual line voltages. Form the imbalance support \(\Gamma\) on paired nodes with one edge per distinct pair having \(d>0\). Under the [signed-graph switching law](https://davinci.fmph.uniba.sk/~matok1/diplomovka/sources/Zaslavsky-former.pdf), switching a sheet name toggles all incident signs. Choose a spanning forest, switch its signs to positive, and keep one fundamental-cycle parity per nonforest edge. Exactly \(\beta=|E|-|V|+\#\mathrm{components}\) bits reconstruct every aggregate sign. This is minimal in the fixed-labeled-base model: all \(2^\beta\) choices give different abstract weighted lifts modulo sheet switching. No claim is made that all these are actual tournaments. Loops and \(s,d\) are already supplied, and base automorphisms, if unpinned, can identify some choices. Unlike the individual-line voltage atlas, balanced parallel lines have disappeared from this phase record.

For the actual complement metagraphs, complete fixed-spine enumeration gives:

| Order | Folded nodes | Paired nodes | Unbalanced links | Components including isolates | Independent bits |
|---:|---:|---:|---:|---:|---:|
| 4 | 3 | 1 | 0 | 1 | 0 |
| 5 | 10 | 2 | 0 | 2 | 0 |
| 6 | 34 | 22 | 75 | 1 | 54 |
| 7 | 272 | 184 | 3377 | 1 | 3194 |
| 8 | 3528 | 3352 | 399479 | 1 | 396128 |

A negative triangle already appears at order six on converse pairs of masks \((2,256),(9,11),(24,123)\), with differences \(-2,-2,-2\) in the first-mask convention. Thus no orientation of all sheet labels erases opposition. Direct Gray traversal of the \(2^{21}\) gauges gives the minimum number of negative imbalance links as **19**, and the weighted minimum (cost \(d\) per negative edge) as **44**. A Gray step flips one vertex, so only its incident edges need updates. Minimizing stored cycle bits and minimizing the number of crossed-looking links are distinct problems.

The even operator acts on functions constant across each pair, the odd operator on those changing sign (zero on fixed nodes). Between paired nodes their entries are \(s\) and \(a-b\); odd data never propagate through a fixed vertex. At paired endpoints the same/cross ending-sheet walk counts are the half-sum and half-difference of even/odd readings. This is the magnitude/relative-phase distinction from the earlier Moore return maps, now with literal integral decoders.

## How many arrangements fit only the visible folded counts?

Suppose magnitudes, loop splits and phase bits have not been supplied. For a fixed labeled folded base let \(s_e\) be the total across each distinct paired–paired link. The exact number of abstract aggregate lifts modulo sheet naming is
\[
\frac{\prod_P(L_P+1)}{2^{|V_1|}}
\sum_{U\subseteq V_1}
\prod_{e\notin\delta U}(s_e+1)
\prod_{e\in\delta U}[s_e\text{ even}].
\]
This is Burnside on natural allocations \(a_e\in[0,s_e]\): a cut replaces \(a\) with \(s-a\), so fixes only the midpoint when it exists. Only cuts constant on components of the odd-total support survive. Loop allocations are independent; degrees and the folded counts are unchanged for every lift. At order six there are 90 paired–paired links and the odd-total support is connected, giving **93,905,650,759,005,434,632,627,814,400,000** abstract lifts. At seven the count has 1,276 digits. These are allowed abstract rearrangements before enforcing native tournament ports, not claims of distinct tournament realizations. Magnitude and cycle buckets remove this exact ambiguity.

## A reversible procedure for all levels

**Name cheaply first.** Initialize by fixed/paired tags. At each round replace a name by the tuple of its old name, the counts of blue/black loops, and for each old bucket and color the sum of outgoing incidences to that bucket. Sort tuples and number them by natural numbers. On the actual folded graph the counts of names evolve as \(1\) at order 3 (its two unlabeled vertices are symmetric), \(2\to3\) at 4, \(2\to9\to10\) at 5, \(2\to29\to34\) at 6, \(2\to244\to272\) at 7, and \(2\to2342\to3528\) at 8. Thus two rounds suffice through order eight to name all vertices at orders 4 onward from the actual adjacency and tags alone. This does not reconstruct from the original degree list or prove two rounds suffice at all orders. For exact naming when refinement ties, individualize tied vertices recursively and take the lexicographically smallest full incidence list. To replay, enumerate fixed-spine masks in lexicographic nonconsecutive pair order, label a mask's class by walking every Hamilton path in its tournament and rerooting the chord mask, then tally colors and the destinations of complements.

**Use joint buckets when needed.** For \(k\) ordered distinct marked nodes, store the count of each complete marked induced pattern (tags, loops, both edge counts). Dropping marks sums over extensions. A generating family with only natural coefficients is \(\sum_{\rm placements}\prod_i(1+z_i)^{b_i}\), where \(b_i\) are that placement's incidence counts. It counts choices from buckets. Substituting \(z_i=y_i-1\) recovers the exact bucket-value histogram; temporary alternating signs are used only for inversion, not storage. At full arity the support identifies the entire object and its lexicographically first labeled copy. This extends to any choice of binary incidence relations. No fixed-radius completeness is assumed: a degree-three weighted alternating \(1,2\) cycle of length \(4r+4\) and two such cycles of length \(2r+2\) have the same radius-\(r\) rooted bucket histogram and odd degree, but different connectivity. This is a countermodel to unrestricted locality, not a claim either graph is a native tournament metagraph.

**Keep growth in one list, not independent list columns.** For a finite prefix of orders, add literal lines and their incidence flags as separate objects, tag all objects by order and type, and retain every requested relation: incidence, opposite flag, reflection, two-ended parent, and so on. Use the same full marked histogram for the entire relational prefix. It reconstructs each finite prefix with all alignments intact. Isomorphism of every such prefix gives a global isomorphism, by taking a branch in the finitely branching tree of compatible prefix isomorphisms. This is an all-level exact format for the specified carrier, not an efficiency claim. The previous \(41/58\) parent discrepancy is why one cannot replace actual parent line objects by only their endpoint classes and color.

**Separate topological reading.** In the single-arc cube (not the blue/black carrier), one can bucket flags in the barycentric quotient: a signed coordinate orbit of length \(\ell\) with positive return contributes \(1+2\sum_j z_j^\ell\), recording at which step it enters a flag; negative return forbids inclusion. Burnside followed by retaining all occupied steps counts rank flags. At the very top, for \(n\ge4\), the ordinary or converse-merged quotient has no codimension-one stabilizers: a possible reflection must come from a vertex involution with \(r\) transpositions, and on the wedge-square chart the codimension is \(r(n-r)\), or \(\binom n2-r(n-r)\) for its negative, both at least two. Adjacent top cells therefore give a signed incidence matrix on the connected dual adjacency graph. Forest elimination leaves either zero (consistent orientation) or a single invariant factor two (orientation reversal). The orientation character is \(\operatorname{sgn}(\pi)^{n-1}\), with an extra \((-1)^{\binom n2}\) from converse. Consequently the torsion part of the next-to-top integral homology is exactly \(C_2\) for ordinary even \(n\) and for converse-merged \(n\not\equiv1\bmod4\), and zero in the orientable cases. Thus alternating signs can encode an actual topological obstruction too, but flag counts and a signed boundary incidence are not interchangeable observations. This extends the flag-count observation from internal exploration.

The short grammar is **node count, joint destination count, imbalance magnitude, cycle bits, marked growth relations**. Stop where the readout is faithful, instead of treating every loss of a mark as harmless.
