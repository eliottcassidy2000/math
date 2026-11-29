# The odd-order blue involution and the information in three walks

For every odd order at least five, the blue multigraph on self-converse tournament classes has a canonical two-sheet quotient. At order five its sheet exchange interchanges the 11-path and 13-path classes. Its two sheets have different Hamiltonian counts modulo four at every odd order. At orders seven and nine it generates the whole group of blue vertex automorphisms. Including paired-black edges distinguishes every owner through order eight, even if the only measurements recorded are the numbers of walks of lengths one, two and three.

## A blue symmetry at every odd order — PROVED

Use the fixed Hamiltonian path on positions 0 through $2k$, its positional reflection $R$, and the complement $C$ on the free arcs (all pairs except consecutive positions). A blue tiling is a reflection-fixed word. Its owner is a self-converse tournament class. A blue edge is the unordered pair of tilings $\{t,Ct\}$, with every parallel copy retained.

**Theorem.** At $n=2k+1\ge3$, simultaneously reversing the $k$ pairs exchanged by an involutory anti-automorphism of a self-converse tournament gives a well-defined, fixed-point-free involution $J$ of the unmarked self-converse classes. It acts on actual blue edges and preserves incidence and multiplicity. For $n\ge5$ it acts freely on blue lines as well as owners. The projection to orbits is a degree-two graph covering, counting both incidences of a loop.

**Proof.** Every self-converse tournament has an involutory anti-automorphism $\rho$, and all such choices are conjugate under its automorphisms. Indeed the automorphism group has odd order (an involution cannot swap the ends of an arc). In the order-doubled group including anti-automorphisms the Sylow 2-subgroups have order two. A conjugator between them can be chosen orientation-preserving by multiplying by the source involution if necessary. Hence simultaneous reversal of the transposed pairs gives the same unmarked owner for every $\rho$. The operation retains $\rho$ as an anti-involution, so applying it twice restores the tournament.

For freeness, remove the arcs in the $k$ transposed pairs, obtaining the hollow frame. The unique fixed vertex $f$ and the missing pairs are intrinsically recognizable. Write each pair as $x_i\to f\to y_i$. Its missing bit records the orientation of $x_i y_i$. The frame automorphism group acts faithfully on the tournament induced by the $x_i$, hence has odd order. Any isomorphism of completed tournaments can be adjusted by the target automorphisms to respect the two markings, by the preceding conjugacy argument. It would then have to send the completion bit vector $v$ to $1-v$ by a permutation of odd order. Iterating this permutation an odd number of times proves this impossible. This is the simultaneous all-pairs member of the [hollow-frame cube construction, §§3–6](../odd_blue_spectrum_hollow_cubes_20261020/ODD_BLUE_SPECTRUM_AND_HOLLOW_CUBES.md).

The additional observation concerns incidence. On **every** blue word the move is translation by the *same* mask

$$
 U=\{\{i,2k-i\}:0\le i<k\}.
$$

The smallest separation of a listed pair is two, so the entire mask consists of free arcs. It is reflection-invariant. The translations $t\mapsto t\oplus U$ and $C$ commute. Thus both endpoints of each actual line are transformed together into the endpoints of another actual line. This proves adjacency preservation, including multiplicities, without a rigidity assumption on the owners. For $k\ge2$, $U$ is nonempty and a proper subset of the free arcs. A line fixed as an unordered pair would require $U=0$ or $U$ equal to the full mask. Every edge orbit consequently has two distinct literal edges. Since owners also act freely, each incidence at a quotient vertex lifts uniquely at either choice of vertex above it. A line to the other sheet of the same owner orbit projects to a loop with two incidences. At $n=3$ the full mask equals $U$ and the unique blue edge is fixed with its ends exchanged. This is the boundary of the covering statement. ∎

The cited hollow-frame packet, §7, exhibits node 271 with blue neighbor 21 and all-pairs mate 267 at order seven. The relevant incidence test sends the **edge** 271–21 to 267–217, both of multiplicity one. A deck involution can exchange vertices at distance greater than one. The proof needs the common positional mask. A switch chosen separately in each hollow frame need not have that property. At even order the central mirror pair is a forced path arc, so reversing the whole matching does not define this action on blue words.

**Path-count consequence.** Let $q(T)$ be the paired-black degree of an SC owner, $g(T)$ its automorphism order and $H(T)$ its number of Hamiltonian paths. Combining the blue symmetry with the [paired-black degree formula, §2](../merged_metagraph_black_quotient_bridges_20261020/README.md) gives

$$
 \frac{H(JT)}{g(JT)}-\frac{H(T)}{g(T)}
   =2\bigl(q(JT)-q(T)\bigr).
$$

Thus the two blue sheets support exactly the same blue degree, and their normalized Hamiltonian counts differ by twice a signed black-degree difference. In particular, a one-unit difference for a pair of rigid owners gives consecutive odd path counts. At order five the rigid pair $11,13$ has paired-black degrees 4 and 5. Using this as an integer-target construction would require controlling these degrees and the automorphism orders.

## The same switch exchanges the two odd Hamiltonian residues — PROVED

**Theorem.** For every self-converse tournament $T$ of order $2k+1$ with $k\ge1$,
$$
 H(JT)-H(T)\equiv2\pmod4 .
$$
In particular the two Hamiltonian counts always differ, including when the owners have different automorphism orders.

The folded tournament has one vertex for each mirror pair. Both choices of starting endpoint in pair $i$ have the same parity of outgoing arcs to pair $j$. These parities orient the fold. An invariant odd cycle cuts at its fixed vertex and opposite matched edge into two mirrored paths. The terminal matching arc selects exactly one sheet to close them. On any nonempty subset of pairs, the combined parity of such closures is the Hamiltonian path parity of the induced fold, hence one. Summing over its $2^k-1$ nonempty subsets and applying the odd-cycle formula gives the claimed difference. The support-by-support proof, consequences for cycle lengths, and two covering types are in [the sheet residue theorem](SHEETS.md), using [THM-5136, folding by a converse symmetry](../../../01-canon/theorems/THM-5136-folding-a-tournament-by-a-converse-symmetry-invariant-cycle-parities-doubly-regular-tournaments-and-the-character-of-two.md) and [THM-002, odd-cycle formula](../../../01-canon/theorems/THM-002-ocf.md).

**FINITE-EXACT.** The complete lists have 4, 44 and 1,376 sheet pairs at orders 5, 7 and 9, respectively. At seven, two distinct pairs both realize $(67,69)$. At nine, the five consecutive pairs realize $(559,561)$, $(1883,1885)$, $(2273,2275)$, $(2731,2733)$ and $(2805,2807)$. All these consecutive pairs are rigid. These are consecutive Hamiltonian counts under a simultaneous matching-arc move. Selecting a sheet pair for a prescribed integer remains open.

## What survives on individual layers — FINITE-EXACT

Here a vertex automorphism preserves multiplicities. Permutations of indistinguishable parallel edge copies are excluded. Omit blue-isolated owners when computing the blue group. Stable blue refinement starts with one color and repeatedly records each vertex's weighted degree into every current color, keeping its old color. Any automorphism fixes each final cell setwise.

| Order | Number of active blue owners | Stable blue cells | Group on those owners |
|---:|---:|---|---|
| 4 | 2 | 2 singletons | trivial |
| 5 | 8 | 2 cells of 4 | dihedral of order 8 |
| 6 | 12 | 12 singletons | trivial |
| 7 | 88 | 44 pairs | cyclic of order 2 |
| 8 | 176 | 176 singletons | trivial |
| 9 | 2,752 | 1,376 pairs | cyclic of order 2 |

At five the blue graph is a square with a pendant leaf at each corner. In the [small atlas](../merged_metagraph_black_quotient_bridges_20261020/census_n5.json) the rotation by half a turn acts as $(0\;9)(1\;8)(3\;6)(5\;7)$. Owners 3 and 6 carry 11 and 13 tilings. Their outside neighbors 2, 5 and 7 meet them with identical colored multiplicities. At owner 1 the two connections have opposite colors, and owner 8 meets only the 13 side. These two exterior observations are all their exterior discrepancies. At four, forgetting color after black pairing makes the two leaves at the 5-tiling owner interchangeable. Their original colors and masses 1 and 2 recover which leaf is which.

**Why the pairs at seven and nine force the group.** Between two equitable doubletons, the weighted adjacency matrix has equal row sums and equal column sums. In either independent ordering its form is

$$
 \begin{pmatrix}a&b\\b&a\end{pmatrix}.
$$

An automorphism can only exchange the two members of each cell. Whenever $a\ne b$, the swap choices on the two cells must agree. The graph of such constraints has one connected component of size 44, respectively 1,376, in the two atlases. Hence all swaps must agree everywhere, and $J$ realizes the simultaneous exchange. This argument gives a general test for further orders having a doubleton stable partition. Stability of a doubleton partition at larger odd orders is open here.

## Three literal walks distinguish all owners through eight — FINITE-EXACT

Let $B,Q$ be the two incidence adjacency matrices (loops doubled on the diagonal), and set $A=B+2Q$. Define $w_r=A^r\mathbf1$. A walk at an intermediate owner may choose a fresh incidence. This is a walk in the actual owner multigraph. Fixing a tiling throughout and iterating $C$ would instead have period two. The first observable $w_1$ is the total merged tiling mass.

| Order | Owners | Distinct $w_1$ | Distinct $(w_1,w_2)$ | Distinct $(w_1,w_2,w_3)$ |
|---:|---:|---:|---:|---:|
| 4 | 3 | 3 | 3 | 3 |
| 5 | 10 | 8 | 10 | 10 |
| 6 | 34 | 23 | 33 | 34 |
| 7 | 272 | 118 | 271 | 272 |
| 8 | 3,528 | 423 | 3,525 | 3,528 |

At six the transitive owner and owner 33 each have one blue edge to a mass-17 owner. Their third walk counts are 469 and 507. At seven, owners 141 and 270 both give $(2,164)$, then separate at 16,324 and 16,284. At eight, the three colliding second-step profiles are $(2,292)$, $(10,1908)$ and $(490,275888)$. The last pair has 215 and 220 distinct neighbors despite the equal first two moments.

Consequently the full colored weighted multigraph has trivial vertex automorphism group at these five orders. Its coarsest equitable partition is discrete, since every equitable partition preserves all $w_r$ on each cell. A further distinction is visible at orders 5 through 8. On replacing $A$ by $Q$, the three walk counts distinguish every black-active owner, and all pure-blue owners have the zero vector. The three-walk threshold for the combined graph is attained at orders 6, 7 and 8. No bound for larger orders follows from the table.

## Exterior modules and exact elimination

**FINITE-EXACT.** At each $4\le n\le8$ the weighted two-color multigraph has no proper external module containing at least two owners. Here $S$ is a module when every $w\notin S$ has the same ordered pair of blue and paired-black multiplicities to every member of $S$. Arbitrary internal relations and loops are allowed. This result applies even when the members have different internal degrees, a case the equitable-partition test alone does not decide.

The certificate uses two pivots. Separate a pivot from the other owners. Repeatedly partition each cell by each member's actual colored incidences to owners outside that cell. A module avoiding the pivot stays in a single cell throughout. Pivots 0 and 1 each refine to singletons at all five orders, hence a nontrivial module must contain both. Starting with 0 and 1, repeatedly adjoin every outside vertex distinguishing an included vertex from 0. This smallest containing module is the entire graph in each atlas.

**PROVED.** There is an all-order elimination which preserves colored walk counts. Let $S,D$ be respectively the strongly connected and nonstrong tournament owners. Every actual line has a strong end by [THM-4953, lines and strong ends](../../../01-canon/theorems/THM-4953-every-metagraph-line-joins-a-strong-closed-end-to-an-open-end-whose-cut-set-is-counted-exactly-blue-lines-join-only-eternally-blue-values-fibres-1-3-5-carry-1-n-2-5n-15-lines.md). Thus for each $c\in\{B,Q\}$, $A^c_{DD}=0$. In any walk from $S$ to $S$, consecutive visits to $S$ are either a single edge with color $c$ or a two-step excursion with colors $c,d$ via one member of $D$. The first transition matrix is $A^c_{SS}$ and the second is $A^c_{SD}A^d_{DS}$. Concatenating these four ordered two-letter and two single-letter transitions enumerates all such walks uniquely by their times of return. Endpoint identity in $D$ can be retained by leaving the summation index of the matrix product marked. This reduction explains how a motif can be removed with its boundary information intact even when no owners can be merged as modules.

Run `python3 05-knowledge/results/metagraph_interacting_blocks_20261129/modules.py`. The inputs are the [orders 4–7 census](../merged_metagraph_black_quotient_bridges_20261020/README.md), [order-eight merged atlas](../metagraph_order8_20261023/README.md) and [order-nine blue edge atlas](../blue_quotient_20261020b/census.md). The $n=8$ IDs use that atlas's own numbering. Coverage at nine is blue-only.
