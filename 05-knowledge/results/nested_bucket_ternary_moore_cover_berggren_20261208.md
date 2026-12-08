# One parent, three children: nested counts, odd Moore covers, and a Berggren obstruction

Continuation of the [four-probe tetrahedron](four_probe_tetrahedron_absorption_radix_carry_20261208.md), [natural-number metagraph buckets](metagraph_natural_bucket_atlas_even_odd_20261208.md), [Berggren leg-swap conjugacy](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), and [odd tournament-indexed Moore rings](tournament_matrix_odd_moore_ring_7_21_20261208.md).

## The algebra of nesting actually has three children

Use a finite ledger with a universe \(U\) of line records in a common convention and fixed outside marks. For example take reflection orbits of physical lines, counting a blue orbit once and a black twin orbit once. Let \(K\subseteq U\) be the black twin records eligible for a same-sheet versus cross-sheet test (both endpoints paired in the chosen comparison), and \(X\subseteq K\) the crossed records. The two observations do not give four peer outcomes. Their possible bit pairs are \((K,X)=(0,0),(1,0),(1,1)\); \((0,1)\) is forbidden. The disjoint children of the parent \(U\) are uniquely
\[
B=U\setminus K,\qquad A=K\setminus X,\qquad C=X.
\]
The first is *outside this test*, not necessarily all blue. The natural counts are \(|U|-|K|,\ |K|-|X|,\ |X|\), with inverse by cumulative sums. On a fixed two-ended comparison a change of one sheet name swaps \(A,C\) and fixes \(B\). This is the underlying 1+2 converse structure, rather than a four-way unconstrained arity. The original blue/mirror/black/crossed four **probes** still have their harmonic tetrahedron; the parent-plus-partition is a new typed object derived from two nested probes, not an assertion that the four probes were disjoint.

This works at the level of idempotents. On functions of a record, the diagonal projection operators \(P_K,P_X\) obey \(P_KP_X=P_X\). The complete set of pairwise orthogonal projections induced by them is
\[
I-P_K,\quad P_K-P_X,\quad P_X.
\]
The fourth Boolean product \((I-P_K)P_X\) is identically zero. Thus refining a ledger repeatedly gives a genuine rooted ternary tree of address descriptions, with each node the sum of its three children. Empty children are allowed. No counting claim about equal-sized children follows from a nested pair alone.

## Why the first nontrivial Moore cover is ternary, not binary

Every finite connected simple degree-two graph is a cycle. It attains the Moore bound \(1+2D\) at diameter \(D\) exactly when its length is odd. Every connected \(d\)-sheet cover of \(C_m\) must itself be \(C_{md}\). Thus for odd \(m\) the connected cover is Moore exactly when \(d\) is odd, and **three is the least nontrivial possible covering degree**. The branching is in the fibers of the projection; every graph vertex still has graph degree two. In contrast the internal graph degree in the rooted address tree is four: one parent and three children.

There is a sharper formulation using a cyclic sheet coordinate in \(\mathbb Z/d\). Put increments on the edges and add them around the base cycle. Changes of origin at each vertex remove all increments except the seam sum \(s\). The lift has \(\gcd(d,s)\) connected components, each of length \(md/\gcd(d,s)\), because every lap adds \(s\) to the sheet. On a tree the increments can all be removed, since there is no cycle. For two sheets an even crossed count gives two separate odd cycles, while odd gives one even cycle. Neither is a connected degree-two Moore lift. For three sheets \(s=0\) gives three separate copies; \(s=\pm1\) gives the connected odd Moore lift, with those two nonzero phases exchanged by reflection. The three **children of a vertex** and the three **possible seam sums** are different ternary sets.

The tower
\[
\cdots\longrightarrow C_{9m}\longrightarrow C_{3m}\longrightarrow C_m
\]
uses residue reduction, which sends edges to edges by steps \(\pm1\). Over a fixed base vertex there are exactly three children per vertex at the next level. For \(m=7\) it contains the physical odd rings \(7\to21\to63\); their diameter pairs \((D,D+1)\) give
\[
(3,4)\to(10,11)\to(31,32).
\]
The lower coordinate satisfies \(D\mapsto3D+1\), the upper coordinate \(D+1\mapsto3(D+1)-1\), directly from tripling \(2D+1\). This gives the old \((3,10),(4,11)\) numbers a literal graph mechanism, but it is not a Collatz rule (there is no parity selection or division) and it does not lift Hamiltonian-path feasibility through the \(7,21\) gaps.

## A reflection-equivariant Berggren address dictionary, and where it stops

Use [the previously checked three Berggren maps and leg swap](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) on \(t=m_0/n_0>1\):
\[
A(t)=2-1/t,\qquad B(t)=2+1/t,\qquad C(t)=t+2,\qquad J(t)=(t+1)/(t-1).
\]
The ranges \((1,2),(2,3),(3,\infty)\) are disjoint. The primitive trees with opposite leg orders have roots \(2,3\) and are exchanged by \(J\); at the letter level \(A\leftrightarrow C\), \(B\) fixed. The \(3^k\) distinct words of depth \(k\) map to the marked fiber above 0 in \(C_{m3^k}\) by
\[
w_0w_1\ldots w_{k-1}\ \longmapsto\
m\sum_{i=0}^{k-1}\epsilon(w_i)\,3^i
 \pmod{m3^k},
\qquad \epsilon(A)=-1,\ \epsilon(B)=0,\ \epsilon(C)=1.
\]
Balanced ternary makes this bijective: the sum without \(m\) runs from \(-(3^k-1)/2\) to \(+(3^k-1)/2\) with each integer once. Appending a trit has parent given by reduction on the covering tower. Exchanging the outer branches is exactly negation on residues. The one fixed *address* is \(B^k\); the underlying rational triple still exchanges leg sheets, so this is not a claim that it has equal legs.

A full Moore arclength step moves from base fiber to base fiber; the return after \(m\) such steps acts on the chosen fiber by adding \(m\), i.e. adding one to its balanced ternary address. At the integer level the carry rule is therefore exact and compatible with deletion of the last letter. But this return cannot in general be a single rational projective map acting on the finite set of positive Berggren slopes.

At depth one there is a rational Möbius rotation: the first three children of slope 2 are \(3/2,5/2,4\), and \((154t-481)/(76t-214)\) cycles them in that order. **It stops at depth two.** If a rational Möbius map acted by one cycle of length \(3^k\) on these distinct slopes, its \(3^k\)-th power would fix three points and hence be the identity. It would have exact order \(3^k\) in \(\mathrm{PGL}_2(\mathbb Q)\). The eigenvalue ratio of any finite-order element is a root of unity \(\zeta\) with \(2+\zeta+\zeta^{-1}=(\mathrm{tr}M)^2/\det M\) rational. The algebraic integer \(\zeta+\zeta^{-1}\) is thus one of \(-2,-1,0,1,2\), allowing orders only \(1,2,3,4,6\). A nine-cycle, and every higher ternary return, is impossible on the actual rational slopes via one Möbius rule.

There is no contradiction with the arithmetic projective chart: translation by 2 has exact order \(3^k\) *after reduction* mod \(3^k\) on the affine residues. On positive primitive slopes one sees the honest nonreturning ray \(2,4,6,\ldots\), using the repeated \(C\)-move. The finite rotation carries compatible addresses; the geometric orbit need not be periodic. See the [older ternary modulo-27 collision analysis](berggren_27_catalan_petersen_closure_20261208/README.md) for a different readout, reduction of the three actual Euclid parameters, which can lose branches.
