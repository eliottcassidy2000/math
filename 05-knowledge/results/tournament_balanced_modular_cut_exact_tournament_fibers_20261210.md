# Exact tournament fibers of balanced modular cut measurements

December 10, 2026. The [full balanced cut lattice](tournament_balanced_ternary_cut_integral_smith_lattice_20261210.md) has many invisible vertex potentials modulo primes dividing the block size. On actual \(\pm1\) tournaments, almost all those linear possibilities are infeasible. At primes at least five the strong class is recovered exactly. Prime three is exceptional: it admits a cyclic, rather than merely directed-cut, ambiguity.

Let \(n=3k\), fix an odd prime \(p\mid k\), and for each labelled tournament read its signed cross-flow for every ordered balanced ternary partition, reduced modulo \(p\).

* For \(p\ge5\), the complete fiber of a tournament consists exactly of the cyclic rotations of the linear order of its strongly connected components, leaving every component internally unchanged. In particular a strongly connected tournament is uniquely recovered.
* For \(p=3\), the same statement holds on nonstrong tournaments. A strong tournament has either a singleton fiber or precisely one partner: the partner exists exactly when the tournament is a blow-up of the directed 3-cycle with three nonempty modules, and is obtained by reversing all three intermodule orientations while leaving the modules internally unchanged. The three modules, when they exist, are uniquely determined as an unordered partition.

If \(p\nmid k\) is odd, there is no ambiguity on the whole linear edge space by the balanced cut lattice and hence none on tournaments.

## From the ambient kernel to a finite orientation condition

If \(A,B\) have the same reads, the lattice theorem gives vertex potentials \(a_i\in\mathbb F_p\) with
\[
 B_{ij}-A_{ij}=a_j-a_i\quad \text{in }\mathbb F_p.
\]
Since entries are signs, a difference is \(0\), \(+2\), or \(-2\), and these three residues are distinct. Equal-level pairs therefore have the same edge. Across distinct levels, exactly one orientation of \(A_{ij}\) has the required difference; that orientation is constant across every pair of the two levels, and \(B\) reverses it.

After subtracting one of the potential levels from all \(a_i\), the set of levels lies in \(\{0,2,-2\}\). Both nonzero levels can occur together only if their difference \(4\) belongs to \(\{0,\pm2\}\) modulo \(p\), which for an odd prime means \(p=3\). Thus for \(p\ge5\) a distinct partner is a reversal of a single one-way cut. The strongly connected components of a tournament are totally ordered by domination: two opposite directions between different components would combine with internal directed paths to merge them, and a directed cycle of components would likewise merge them. Hence a one-way cut has the first several components on one side and the rest on the other, and reversing it just rotates their order. Conversely every such rotation is a potential difference (choose two levels separated by \(2\) with the suitable sign). The two-level analysis holds unchanged for \(p=3\).

If all three levels occur modulo 3, their differences force the three uniform cross orientations to be cyclic. A blow-up of a directed 3-cycle is strongly connected regardless of the internal orientations, since a traveller can use the other two groups to return to any point of its own group. The reverse cyclic orientation gives a partner with the same cuts by assigning the three potential levels appropriately. Finally, any proper tournament module meeting two of the three classes must contain the entire third class: an outside vertex there sees the first two classes with opposite orientations. Applying this argument cyclically forces it then to contain every class, a contradiction. Therefore every proper module stays inside one of the three given classes; those classes are the unique maximal proper modules. Consequently the partner is unique, and there is no mixing between strong and nonstrong fibers.

At \(n=57\), \(k=19\), for example, the ambient mod-19 kernel has \(56\) dimensions but every strong signed tournament is still determined by its balanced modular cuts. At \(n=9,\ k=3\), three cyclic blocks of three vertices give an explicit nontrivial strong ambiguity. The distinction comes from the allowed differences of signs, not from changing the measurement system.

## What if exact scores are kept?

Adding the ordinary (integer) score vector rules out every nontrivial directed-cut rotation, since vertices on each side gain or lose all the cross-cut comparisons. At prime 3, if the cyclic modules have sizes \(a,b,c\), reversing the cycle changes the signed score of a vertex in the first module by \(2(c-b)\) up to the overall cyclic orientation convention, and cyclically for the other modules. Thus exact scores leave precisely the balanced 3-cycle blow-up pairs (all three modules have size \(k\)). At \(p\ge5\) exact scores plus the balanced modular data recover *every* tournament. This identifies a difference between the signed ambient lattice, its score-free quotient, and the realizable discrete tournament fiber.
