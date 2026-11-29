# An order-24 permutation distinguishes the two nine-tiling classes

**PROVED.** A single-arc reversal can preserve the Hamiltonian count while changing which flank residues admit an order-24 permutation on the reflected path flags. The two five-site owners of mass nine require residues 1 and 3 modulo 8. A different twelfth-power question in the Monster determines exactly which order-12 elements of the Baby Monster double their order in its central cover.

## Which reflections have a faithful cyclic extension?

Let a finite set carry an involution \(R\) with \(f\) fixed points and \(t\) exchanged pairs. There exists a permutation \(s\) of **exact order 24** with \(s^{12}=R\) precisely when
\[
       t>0,\qquad 4\mid t,\qquad f\ge3 \ \mathrm{or}\ t\ge12 .
\]

Every cycle length of \(s\) divides 24. Cycles of lengths 8 and 24 contribute four and twelve exchanged pairs, respectively. Every other cycle length divides 12 and fixes its entire support under the twelfth power. Order 24 requires both factors 8 and 3 in the least common multiple. If there is no 24-cycle then some cycle on the fixed support must have length divisible by three. Conversely any four prescribed pairs form the opposite points of an 8-cycle, and any twelve form the opposite points of a 24-cycle. Group the pairs in fours and add a 3-cycle on fixed points if possible. If there are fewer than three fixed points, use twelve pairs for a 24-cycle and group the rest in fours. This also gives minimum faithful permutation degree 11 for the cyclic group of order 24, attained only by the cycle type \((8)(3)\).

For a self-converse tournament let a flag be a Hamiltonian path modulo tournament automorphisms. Reverse the path and take the converse tournament to obtain the involution on flags. Identifying the converse with the original owner is well-defined on these orbits. Its fixed flags are the blue tilings. The following data use the repository's five-site fixed-path masks. [THM-643, blue/black line parity](../../../01-canon/theorems/THM-643-blue-black-line-parity-structure.md) · [Five-site flags and labels](../torsion_thresholds_square_sum_20261129/README.md)

| Mask | Hamiltonian paths | Fixed flags | Exchanged pairs | Least change reaching the 11-flag profile |
| ---: | ---: | ---: | ---: | --- |
| 4 | 9 | 1 | 4 | Add two fixed flags |
| 5 | 9 | 3 | 3 | Add one exchanged pair |
| 6 | 11 | 3 | 4 | Already has cycle type \((8)(3)\) available |
| 13 | 13 | 3 | 5 | Remove one exchanged pair |

On the original nine flags the distinction is already visible in the order-eight part. Mask 4 admits an 8-cycle whose fourth power is the reflection, while mask 5 has just three exchanged pairs, one pair short. On the eleven flags, an 8-cycle with prescribed fourth power is specified by cyclically ordering the four pairs and choosing one representative of each, up to simultaneous reversal of the representatives by a half-turn. This gives \(3!\cdot 2^3=48\) choices. The two 3-cycles on the fixed flags yield **96 generators and 12 cyclic subgroups**. Each nine-profile occurs inside the eleven as a reflection-invariant subset. Every choice of one nine-subset of each type fills all eleven, with exactly **seven** common flags. Indeed the first contains all four pairs and one fixed flag, and the second contains all three fixed flags and three pairs. This gives the minimum common extension under reflection-equivariant injections. The intersection is a set of marked flags. Its cardinality supplies no tournament with seven Hamiltonian paths.

## A flank chosen by a single residue

Let \(T\) be self-converse, with flag mass \(m=H(T)/|\mathrm{Aut}(T)|\) and \(f\) fixed flags. Both numbers are odd by Rédei parity and reflection. Let \(A\) be any tournament of flag mass \(a=H(A)/|\mathrm{Aut}(A)|\). Form the ordered join \(A\to T\to A^{\mathrm{op}}\), with all arcs from earlier to later blocks. Its flag set is the Cartesian product of the three flag sets. Every Hamiltonian path traverses the blocks in order and every automorphism fixes each strongly connected component setwise, since these components are linearly ordered. This holds even when a block is itself a join. Reflection exchanges the first and last factors by reverse-converse, and acts on the middle one by its original involution. Thus
\[
                m'=a^2m,\qquad f'=af,\qquad
                4\mid (m'-f')/2 \quad\Longleftrightarrow\quad a\equiv fm\pmod8 .
\]
Indeed \(a\) is an odd unit and an odd \(m\) is its own inverse modulo eight. If \(a\ge5\), the size conditions of the order-24 test also hold whenever the displayed congruence does. The rigid owners of masses 9, 11 and 5, and the ordered join of the last two of mass 55, supply all four odd residues. For mass 5 one may take the strong four-site tournament. Every self-converse tournament therefore has a flank chosen from these four whose reflected join admits such a permutation.

For the four rows of the table the required residues are **1, 3, 1, 7**, respectively. Masks 4 and 5 differ by the single chord on sites 0 and 2. Sandwiching by the same flanks leaves this a physical one-arc flip. The two joins have equal Hamiltonian count \(9H(A)^2\), but their numbers of blue flags are \(a\) and \(3a\). With \(a\ge5\), residue 1 enables the order-24 action on the first join alone, and residue 3 on the second alone. Repeating a rigid mass-nine flank in an ordered join and optionally adjoining a rigid mass-eleven flank gives infinitely many distinct counts in either direction. No common flank satisfies both congruences. The congruence uses the product of the Hamiltonian flag mass and the fixed-flag count. An action produced by grouping pairs is a permutation of flags; preserving lines between owners would require additional structure. The Hamiltonian counts supplied by this construction remain in the indicated square family.

## How many real arc edits do the embeddings cost?

**FINITE-EXACT at five, PROVED sharp after every common reflected flank.** Give the flags their fixed-path coordinates. At five these are the six free chords in lexicographic order, and Hamming distance counts chord reversals preserving the marked path. For a reflection-equivariant injection of one entire fiber into another, minimize the maximum distance between a flag and its image. This gives a concrete realization of the two nine-subsets inside the eleven, with different physical costs.

| Source and target masks | Minimum on fixed flags | Minimum on exchanged pairs | Minimum on the entire fiber |
| --- | ---: | ---: | ---: |
| 4 → 6 (one-blue nine to 11) | 3 | 1 | **3** |
| 5 → 6 (three-blue nine to 11) | 1 | 2 | **2** |
| 6 → 13 (11 to 13) | 2 | 2 | **2** |

Mask 4 is distance 3, 4, 6 from the three fixed flags 30, 41, 59 of owner 6. All four of its exchanged pairs nevertheless match distinct target pairs in a single flip per flag. For owner 5 the fixed flags 26, 33, 63 match 30, 41, 59, respectively, each in one flip. Its exchanged pairs with representatives 5 and 15 have no target pair reachable in one flip. To reproduce the optima, compute between pairs the smaller of the two possible Hamming distances from a chosen source representative, then minimize the largest distance over injections of like-sized orbits. Fixed flags and pairs use disjoint target orbits, so these minimizations are independent. The [companion](moon_flags.py) checks every injection of these orbit sets.

The table's whole-fiber radii persist on sandwiching both endpoints by the same \(A\) and \(A^{\mathrm{op}}\), with arbitrary \(A\). In fixed-path coordinates all cross-block chords point forward, and Hamming distance adds over the three blocks. Applying an optimal central injection with the two end flags unchanged gives the upper bounds. A globally fixed flag must map to a globally fixed flag, and both central flags are then fixed, proving the lower bounds of three in the first row and two in the last. For the middle row, a map of radius one would have to spend its edit inside the center on every flag, since its source and target centers have different owners. It would therefore fix both end flags. Restricting to any chosen pair of reverse-converse end flags gives a radius-one equivariant injection on the middle fiber, contradicting the two obstructing black pairs. This proves the same sharp bounds on arbitrarily large tournaments.

## The Monster singles out Baby class 12T

**CITED inputs, PROVED consequence.** Fix a Monster involution \(z\) of class 2A. Its centralizer \(C_M(z)\) is the central double cover \(2.B\) of the Baby Monster. Of the ten Monster classes of order 24, precisely **24G** powers to 2A. Its centralizer has order 864. On the Baby side the unique class of order 12 with centralizer order 864 is **12T**. [ATLAS Monster, conjugacy classes 2A and 24G](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) · [ATLAS Baby Monster, classes 12A–12T](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) · [Cummins–Matias on the 2A centralizer](https://arxiv.org/abs/1710.01071)

It follows that **an order-12 Baby Monster element has order-24 lifts to \(2.B\) exactly in class 12T**. To prove this, let \(S_z\) consist of elements of exact order 24 with twelfth power \(z\). They belong to one Monster class. A conjugator between any two of them fixes \(z\), so \(S_z\) is one orbit under \(C_M(z)\). The centralizer of any such element fixes its twelfth power. Hence the orbit size is \(2|B|/864\). The quotient by \(\langle z\rangle\) maps it to one Baby conjugacy class with fibers of size two: both \(g\) and \(gz=g^{13}\) have order 24 and twelfth power \(z\). The image therefore has size \(|B|/864\) and identifies 12T. Either lift of any other order-12 element has order 12. Weighting the ten Monster classes by their sizes also shows that precisely \(16/167\) of all its order-24 elements have twelfth power 2A.

## Which of the two nines extends to 27?

**CITED inputs, PROVED class correspondence.** Each group has two conjugacy classes of order nine, with the same cubic image 3B inside its own group. Ask instead whether an order-nine element is the cube of an element of order 27. This singles out Baby **9A** and Monster **9B**. In fact passage through the central cover identifies these very classes. [Baby Monster power-up rows 3B, 9A, 9B](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) · [Monster power-up rows 2A, 9A, 9B](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/)

For an element \(x\) of order nine in the Baby Monster, one lift \(h\) has order nine and the other \(zh\) has order eighteen. Since \((zh)^9=z\), every Monster element centralizing \(zh\) fixes \(z\). Conversely every lift of an element centralizing \(x\) preserves each of its two lifts, because they have different orders. Hence \(|C_M(zh)|=2|C_B(x)|\). The Baby centralizer sizes 17,496 and 11,664 give 34,992 and 23,328 upstairs. These distinguish Monster classes 18A and 18B among the order-eighteen square roots of order-nine elements with ninth power 2A. Their squares have classes 9B and 9A, respectively. Each of the two Monster nine classes is stable under squaring: the 27-root predicate distinguishes them and squaring preserves that predicate on elements of order nine. Thus the unique odd-order lift gives
\[
      B{:}9A\longmapsto M{:}9B,\qquad B{:}9B\longmapsto M{:}9A .
\]
Class-size weighting changes the proportion admitting a 27-root from exactly \(2/5\) in the Baby Monster to \(20/21\) in the Monster. The latter ratio comes from the factor 20 between its two centralizer sizes, 56,687,040 and 2,834,352.

The two nine-tiling owners also separate by asking whether a further root exists: only the one-blue owner admits an order-eight fourth root of its reflection. One can therefore pair the three distinguished cases across the tournament, Baby and Monster doublets by the truth of their respective extension tests. The map between the two sporadic groups has the actual central-cover construction above. The tournament comparison retains only a Boolean value and supplies no map of sporadic elements to Hamiltonian paths.

The comparison uses the same operation of taking the unique involution of a cyclic order-24 action. The abstract eleven-flag representation forgets whether the ambient Monster involution is 2A or 2B. That distinction is exactly what one needs to pass to the Baby quotient. In the other direction, the arithmetic torsion groups \(C_3\) and \(C_2^2\) have respectively one and three prime-order subgroups. This recovers the earlier assignment of the two PPVW nines by their blue-flag counts. The cyclic lift test predicts different flank residues after making that assignment. The earlier 24-dimensional Niemeier half-swap applies a different lift test to the glue of pure-A lattices, where the six requested labels are precisely the systems with pairable components. [PPVW comparison](../torsion_thresholds_square_sum_20261129/README.md) · [Monster and Niemeier half-swaps](../monster_24_pairing_20261125/MONSTER-NIEMEIER-PAIRED-GLUE.md)

**FINITE-EXACT reproduction.** Run `python3 -B 05-knowledge/results/torsion_24_prime_graphs_20261129/moon_flags.py` from the repository root. It compares the criterion with every permutation cycle type through degree 40, counts the minimum-degree generators for a prescribed matching, recovers the four owners from their marked paths, and computes the Monster class-weight proportion.
