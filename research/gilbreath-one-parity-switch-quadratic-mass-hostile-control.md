# One parity switch can coexist with quadratic collar mass

The [width-8192 actual-prime rank floor](gilbreath-two-selector-8192-physical-collar-mass.md) needs an independent upper bound. The [late odd-toll witness](https://github.com/eliottcassidy2000/each-problem/blob/2c32283abc727f77fae98858ec8854f07a7c6b9b/gilbreath/two-motif-odd-shifts-before-last-toll.md) supplies chronology, not such an upper bound. Here is an exact hostile control: **many odd cells do not require many odd tolls on one marked route**, even with positive integer top entries and any fixed finite parity prefix. This is a local obstruction, not an example of a first wall failure.

## Construction and mass

Let R≥2 be a power of two. Pick a length-R binary word x with odd total parity, and periodically extend it. D=1+S is XOR differencing. Since D^R=1+S^R, row R is zero. Row R−1 is all ones: every entry is the sum of all R bits, because every index less than R is a submask of R−1.

Restrict to the nonwrapping triangle on x₀,...,x_(R−1). For every row e<R−1, each cell reads a nonempty proper subset of the period (the translates of submasks of e). Under uniform choice of the period with odd parity, a proper nonempty subset has a fair sum: flipping one bit inside and one outside preserves odd total and swaps that answer. The sole terminal cell in the triangle is always 1. Therefore the expected total odd mass is
`R(R+1)/4+1/2`.
Some word achieves at least the ceiling. This uses probability only as an averaging existence argument for constructed tapes, not as an independence assumption for consecutive primes.

More strongly, lock any prescribed binary prefix of length B and choose R≥max(2,4B). Keep the remaining bits uniform subject to odd total. For e=0,...,R/2−1 take i=B,...,R−e−1. These cells each read a nonempty proper subset of the unprescribed coordinates, hence remain fair. There are (R/2)(R−B)−(R/2)(R/2−1)/2 such cells, so the expected odd mass is already at least R²/8+R/8 in this interior subset alone. This lets the adversarial tape agree with any finite bank of anchored prime parity data.

## The single switch and the actual integer tolls

Use x₀,...,x_R, with x_R=x₀. The terminal row-R cell has parents 1,1 at row R−1. Choose either parent, then move backward each time through the unique odd parent of the current odd cell (the other parent is zero). Thus the whole route has only **one** nonzero sibling inside the binary triangle, the unit at the terminal 1,1 comparison. This describes a physical nested larger-parent route. Ties at the terminal cell do not matter.

Now replace the raw row by the strictly positive integers 1+x_i. Its first absolute-difference row is exactly the same binary XOR row. At the raw end of the marked path there is a 2 versus 1 comparison, which adds exactly one initial unit toll. The integer route therefore pays exactly two unit tolls, one at each end, with no intervening loss. Its collar still has quadratic odd mass: shifting the raw bits can only change at most R+1 cells, all other rows agreeing exactly.

## What this rules out as a proof strategy

A bound on the *number* of odd tolls, even supplemented with a finite prescribed prime parity prefix, cannot by itself bound the odd-cell mass of a local terminal triangle subquadratically. A usable upper bound for Gilbreath must use an additional property: the actual gap sizes or residues of the prime sequence, the anchor's first-failure geometry, or where the surviving large integer height restricts the interior. Our route ends at zero, not at a nonbinary first-failure cell; nothing here refutes the anchored rank conditions or the conjecture.
