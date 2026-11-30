# The move distance from 23 to 161 and a sharp sevenfold flip

Let $H(T)$ count the directed Hamiltonian paths of a tournament. One move adds a vertex with arbitrary incidences, deletes a vertex, or reverses one existing arc. The seed $S$ is the six-vertex tournament with all arcs from smaller to larger except $4\to0$ and $5\to0$. It has 23 paths. The results concern ordinary path counts on actual tournaments unless a binary digraph is explicitly specified. [Previous three-move calculus](../h23_three_tournament_moves_20261130/README.md)

| Question | Result |
|---|---|
| Fewest moves from $S$ to $7\cdot23$ | Exactly two additions. A shortest route is $23\to39\to161$. |
| Fewest from any choice of 23-path board | Exactly one addition. An eight-vertex 23-path board works. Every 23-path board is within two moves. |
| Single arc reversal $735\to763$ | Attained at order nine, the smallest possible. Eight of the ten changing labelled pentagons of the original $105\to109$ flip can survive. Eight is optimal at every order. |
| Keeping the entire smaller flip inside the larger one | Impossible at every order, even when one may choose a different induced $105\to109$ pair on the same marked comparison. |
| Return from a given tournament with $H=h\ge23$ | A route to $S$ exists within $[23,\max(h,51)]$. The ceiling 51 is sharp. |
| Return from any prescribed integer $h\ge23$ in a binary digraph | A strongly connected loopless oriented graph contains $S$ and returns to it by deletions that read the binary digits of $h-24$. Every tournament completion of that specific construction increases its count when $h>23$. |

## The shortest route and the surviving pentagons

**PROVED with exact finite checks.** Give new vertex 6 the single win against 5. Give new vertex 7 wins against $3,4,5$. These two additions realize $23\to39\to161$. There is no tournament of order at most seven at height 161. For the one-move version, start with $S$ followed in order by two sinks 6 and 7, still at height 23. Adjoin 8 beating precisely $4,6$. The two choices of starting board have different move distances. [All shortest histories, classifications and rooted sevenfold condition](DISTANCE.md)

On the original seven-vertex 105 board, 6 beats exactly $1,2,3,4$ among the seed vertices. The flip $6\to2$ to $2\to6$ gives 109. For the new construction repair the comparisons $\{0,3\}$ and $\{1,6\}$ on both sides of the marked flip. Adjoin 7 beating $0,2,3,4$, then 8 beating only 5. The left and right counts are
$$
 (105,109)\longrightarrow(101,81)\longrightarrow(351,365)\longrightarrow(735,763).
$$
At the end $6\to2$ is still the only comparison to reverse. Of the four original pentagons destroyed and the six created, all four and four respectively survive. After weighting each marked odd cycle by the number of compatible packings on its complementary vertices, the contributions to the $+28$ are $+12,-2,+14,+4$ from lengths $3,5,7,9$. In particular the surviving pentagons by themselves contribute no explanation for a sevenfold height increment. [Witness, weighted inventories, optimality and all-order exclusion](LIFT.md)

## What a paired Chan–Pak construction must supply

For each odd prime $p\ge5$, $p\ne7$, it suffices to realize both $p$ and $7p$, together with the already known small atomic cases. Chan–Pak only needs existence of the two tournaments. Requiring the witnesses to be nested, to share an arc, or to belong to an order-seven symmetry orbit imposes stronger conditions. The pairs $(23,161)$ and $(109,763)$ are both realized here. In the latter case $109$ and $763$ are the right endpoints of the two explicit flips. [Prime and sevenfold reduction with the small cases](../chanpak_two_holes_atoms_20261123/README.md)

There is an exact balance equation for a proposed construction that *does* preserve an induced base flip. Let the smaller counts be $p,p+\delta$, let $s$ be the height on the unchanged complementary vertices, and let $M_-,M_+$ count, with their usual weights, all disjoint odd-cycle packings involving a cycle that crosses the partition. Then the two lifted counts are $ps+M_-$ and $(p+\delta)s+M_+$. To multiply both by seven requires
$$
 s\in\{1,3,5\},\qquad M_-=(7-s)p,\qquad M_+-M_-=(7-s)\delta .
$$
Indeed the internal packings already contribute $ps$, and no tournament has seven paths. These conditions retain both the starting count and the change. For this particular flip, the induced-lift exclusion proves the equations have no joint tournament solution. A single missing comparison in a binary digraph gives a literal path-by-path product by seven. Either filling already forces a product lower bound of nine, even if all cross arcs may be rewired. [Balanced additions at 23](DISTANCE.md) · [One-hole polynomial and positivity obstruction](MATRICES.md)

## Return to 23 and the status of the integer question

**PROVED for every input tournament.** Large boards admit successive deletions retaining a subtournament of height at least 23. The remaining deletion-minimal boards have height at most 45. Exact enumeration connects their ordered strong components to the named seed under the ceiling 51. Conversely, the ordinal sum of three directed triangles starts at 27 and cannot return to any 23 board with ceiling 50 while retaining floor 23. Requiring every step to decrease fails already at 35. Both numerical arrows $35\to27$ and $27\to23$ have witnesses, but the two arrows do not compose at any choice of intermediate tournament. [Proof and full move-graph replay](RETURN.md) · [Independent framed enumeration and explicit connectors](../return23_sharp_ceiling51_monotone35_20261130/README.md)

For the stronger claim about *every odd integer* above 23, one must first realize the integer as $H(T)$. With the existing small cases this is equivalent to the remaining coverage in Chan–Pak's Conjecture 6.2. The return theorem supplies the rest of the trajectory. In the larger matrix class arithmetic descent can be realized directly: for $h>24$ a specified deletion sends $h$ to $24+\lfloor(h-24)/2\rfloor$, then $24$ to $23$. The same construction satisfies $\det(I-A)=256-12h$. Changing the entry and exit to vertices 4 and 2 gives an odd-only version. Write $h=25+2d$; a deletion replaces $d$ by $\lfloor d/2\rfloor$ until $25\to23$. In this version $\det(I-A)=3-h$. The explicitly missing pairs explain why copying the binary descent cannot by itself settle tournament coverage. [Construction, determinant and completion test](MATRICES.md) · [Earlier square-free determinant for arbitrary binary matrices](../binary_matrix_hamilton_inverse_36_20261130/README.md) · [Chan–Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

## What the three arithmetic sources contribute

The dihedral folding project uses, at level 23, the cubic field of $X^3-X-1$ and the imaginary quadratic field of discriminant $-23$. It reports Weil positivity for a bounded support interval and identifies the arbitrary-support step as open for its target. That specific cubic has a literal binary-matrix realization
$$
 C=\begin{pmatrix}0&1&0\\0&0&1\\1&1&0\end{pmatrix},
 \qquad \det(XI-C)=X^3-X-1,\qquad \operatorname{disc}=-23 .
$$
Over $\mathbb F_2$ this polynomial has no root and hence is irreducible. Multiplication by its root acts transitively on the seven nonzero elements of $\mathbb F_8$, since their multiplicative group has prime order and the root is not 1. The orbit graph is a directed seven-cycle with exactly seven spanning paths. Thus $C$ supplies seven literal marks per path on any tournament. As a three-vertex adjacency matrix over the integers $C$ itself has three spanning paths. If the seven orbit positions are turned into a tournament while keeping the cyclic action, the eight possible invariant orientations give heights 175 or 189. The distinction is between attaching seven marks and arranging for seven times as many ordinary Hamiltonian orders. [Dihedral project, target family and current scope](https://github.com/long-mathematics/grand-riemann-hypothesis#target-family) · [Exact matrix and orbit checks](matrices.py) · [THM-5099, sharp seven-symmetry gap](../../../01-canon/theorems/THM-5099-value-refined-scc-recurrence-and-sharp-seven-symmetry-gap.md)

The Ramanujan–Petersson report describes a Lean-checked bound for normalized holomorphic cuspidal Hecke eigenforms of integral weight $k\ge2$ at primes away from the level. Its comparison matches Hecke and geometric traces with the character information retained. The weight-one level-23 form in the dihedral project lies outside that statement. In the finite graph problem we can make our own comparison explicit: the above binary inverse has a scalar determinant that recovers its height, while the tournament flip needs marked cycles *and their complementary path counts*. The two formulas are proved in their respective graph classes. [Ramanujan–Petersson technical report, pp. 3 and 7–8](https://github.com/AxiomMath/RamanujanPetersson/blob/main/TechnicalReport.pdf) · [Matrix comparison](MATRICES.md) · [Marked flip calculation](LIFT.md)

The rank-32 paper combines 32 independent rational points with a Selmer upper bound of 33 and a parity theorem. Its binary relation certificate bounds a class-group dimension; it interprets rows as relations over $\mathbb F_2$. Here the entries of an adjacency matrix specify allowed transitions and ordinary Hamiltonian paths are counted over the integers. The corresponding two-sided certificate for retaining eight pentagons consists of a labelled nine-vertex witness and a separate exhaustive exclusion above eight, made finite by the strong-component growth bound. The linked arithmetic results are sources of proof strategies. The tournament conclusions use combinatorial proofs and the replayable finite checks in this packet. [Rank-32 preprint, Theorem 1.1 and §3](https://github.com/AxiomMath/erh-preprint/blob/main/rank32/rank32_paper.pdf) · [Finite extension certificate](LIFT.md)
