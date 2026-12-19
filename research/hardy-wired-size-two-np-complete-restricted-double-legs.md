# Size two: wiring the double legs makes the zero-loss problem NP-complete

[Riemann's size-two matching reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/8aa77a47aa296b0ef1c700d61bf6fd976eb0f700/research/riemann-wired-polarization-binary-two-matching-boundary.md)
takes the double legs to be universal. If double legs instead have allowed
rows, zero binary valuation is NP-complete even with an ordinary feasible
allocation guaranteed. The double-leg neighborhoods can be identical or
disjoint, i.e. partitioned into blocks. Each row sees only two possible unit
legs, one of each of two colors.

Reduce from perfect three-dimensional matching on equally sized X,Y,Z
with triples F. For every z make one two-slot row for every triple incident
to z. Put a unit leg at each x and y, allowed at its incident rows, and make
|F_z|-1 double legs, each allowed throughout the z-block only. Treat an empty
block in the input as an immediate no. The total load equals capacity, and
exactly two units must arrive in each z-block. A double leg has binary
valuation 0 if it stays in one row and 1 if it splits.

Both units sit in one row of a block iff they are the x and y of that triple.
Then every double leg can fill one other row, losslessly. If the units sit in
different rows, exactly one double leg must split in an optimal completion:
use it for the two remaining singleton slots and fill the other rows whole.
Consequently zero loss is precisely a perfect 3D matching. More generally
the cost is the minimum number of blocks whose two units land in different
rows, over assignments with exactly two units per block.

To ensure the feasibility promise, run ordinary integral max flow on the
constructed instance in polynomial time. If infeasible, no perfect 3D
matching was possible, so output the fixed feasible no-instance with two
rows, one double leg reaching both, and one unit leg forced into each row.
Otherwise use the constructed instance. The zero-loss test is in NP.

This isolates the distinction from universal double legs: size-two itself
is not the tractability threshold. The two unit endpoints, together with
the block where the full row is chosen, are the three coordinates of the
hard problem. The proof concerns the finite combinatorial allocation model.
