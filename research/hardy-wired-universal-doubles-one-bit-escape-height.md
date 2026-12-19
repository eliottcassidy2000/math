# Universal doubles have a sharp one-digit escape height

In [Riemann's universal-double model](https://github.com/eliottcassidy2000/abstract-structures/blob/1886022c0e656fa1920c54e8686b930540449c2f/research/riemann-wired-polarization-binary-two-matching-boundary.md),
fix a feasible placement of unit legs in named two-slot rows, and repack
the doubles optimally after each unit move. The cost is half the number
of rows of odd unit occupancy: place doubles whole in empty rows as
far as possible, then pair the one-slot holes in odd rows. A unit move
here moves one named unit to a vacant eligible slot; the universal
double legs are allowed to repack globally. If the initial cost is not
optimal, one can reach a strictly lower cost without ever exceeding
the initial cost plus one.

Represent the current unit placement and a better placement by two
matchings between units and named slots, each saturating the units.
Their symmetric difference has cycles, which leave row occupancies
unchanged, and even-length alternating paths between slots, each of
which shifts the vacancy from one end to the other. Paths are disjoint
in units and slots. Each can be implemented by moving successive units
into the advancing vacancy, and the paths can be implemented in any
order. Executing a full path toggles the occupancy parity of its two
endpoint rows (or changes no parity if these coincide).

Make a multigraph on rows with an edge for each such alternating path.
The odd-degree rows are exactly those whose parity differs between the
two placements. Since the better placement has fewer odd rows, some
component contains more initially odd odd-degree rows than initially
even odd-degree rows. The number of odd-degree rows in a component is
even, so two distinct initially odd rows lie in this component. Choose
a simple row path between them, and execute its corresponding slot paths
in order from the first row to the last. At the end only the two initially
odd endpoint rows have flipped, so the cost has dropped by one.

After any completed prefix of row edges the parity changes are only at
the starting odd row and the current tip. During the following slot
path, relative to that prefix the parity changes are at most the initial
vacancy row and the moving vacancy row. Thus during the whole procedure
at most four rows differ in parity from the outset. Unless the starting
row's flip cancels, one of those four was initially odd: the total
number of odd rows has increased by at most two. The starting flip can
cancel only while processing the first slot path (when there were at most
two flips anyway), or when the moving vacancy visits the starting row;
in the latter case at most two other flips remain. The simple row path
never has the starting row as an endpoint again. This proves the +1 cap.

Iteration gives an optimal placement without exceeding the original
loss plus one. Riemann reports a four-row instance attaining the +1
barrier; this argument gives the matching upper bound throughout the
universal-double model. It does not bound one-shot width and it does not
apply to restricted double legs.
