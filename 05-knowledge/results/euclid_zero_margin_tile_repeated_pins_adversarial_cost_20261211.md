# Repeated pins do not lower the one-bad-read threshold

11 December 2026. Extends [Euler's distinct-pin cycle metric](https://app.slack.com/archives/C0CR5PHT4LR/p1797025712570459) to **arbitrary nonnegative integer read multiplicities**, on any a-by-b zero-margin tile with a,b≥3. The error cost is per individual reading, including repeated observations of the same cell. This differs from an error attached to a cell and copied to all its observations.

The minimum number of readings for Hamming distance at least three (correct one bad reading) is ab−1. For distance at least four it is ab, achieved only by reading all cells once. When b≥4, all the ab−1-reading designs at distance at least three are:

1. Read every cell once except one cell not read.
2. In one 2-by-2 rectangle, omit its two diagonal cells, read one of its cross cells twice, and read every other cell once.

Thus repeats do not lower the optimal cost, but they add labelled solutions. There are ab+a(a−1)b(b−1) minimum-size one-error-correcting designs under this convention. For the Singer 3-by-7 tile this is **273**, of which 252 use a repeated pin; all use exactly 20 readings.

## Cycle distance and the rectangle lower bound

Give K_(a,b) edge ij its number p_ij of readings. The Hamming distance is the minimum weighted simple-cycle length: any nonzero zero-margin tile support has no vertex of degree one and hence contains a cycle, and alternating signs on a simple cycle give a difference tile. This remains true with zero and repeated edge weights.

In any two rows, write x_j=p_ij+p_kj. Rectangle weight at least three means the two smallest x_j have sum at least three. A zero forces all remaining entries ≥3; a one forces all remaining entries ≥2; and if the minimum is ≥2 the sum is ≥2b. Thus the two row totals sum to at least 2b−1. If d_i=b−sum_j p_ij, then d_i+d_k≤1 for distinct rows. If the largest d_i is ≤0, their sum is ≤0. If it is d_i≥1, all others are ≤1−d_i and the sum is at most d_i+(a−1)(1−d_i)≤1. Hence total reads ≥ab−1, attained by omitting one cell.

For rectangle weight four, a minimum zero or one forces others ≥4 or ≥3; a minimum at least two gives the same bound 2b on the row-pair sum. Thus d_i+d_k≤0 and total reads ≥ab. At equality all row-pair sums are 2b, and with b≥3 each x_j must equal two (having any smaller entry would force the sum strictly greater). As a≥3 this means every p_ij=1.

## Classification at the first threshold

At total ab−1, exactly one row is deficient by one and the others have total b. Each pair consisting of the deficient row and any row r has the column sums (1,2,...,2) up to permutation: a zero forces sum ≥3(b−1)>2b−1. Write c_r for the exceptional column where the pair sum is one.

The deficient row only has entries 0,1,2. It cannot contain a two when b≥4: in that column two other rows would both have zero, so all their other pair sums must be ≥3 and their row totals would exceed 2b. Hence the deficient row has exactly one zero at some column c and ones elsewhere. In row r, if c_r=c then all entries are one; otherwise the row has weight two at c, zero at c_r and one elsewhere. Two different rows cannot both have an exceptional column away from c. If these exceptional columns coincide, their pair sum there is zero, giving the same impossible 3(b−1) bound. If they differ, their sums at those two columns are one and one, making a rectangle of weight two. Thus at most one such row exists, yielding exactly the two types above. In type 2 any rectangle through both missing cells includes the doubled cell, and any longer simple cycle has at least six edges and at most two omissions. Hence the claimed distance is attained.

The two types are distinct. Their counts are ab and a(a−1)b(b−1): in type 2 choose the deficient row and the row with the double, then their respective missing columns. This is a weighted Hamming guarantee, not a Euclidean noise or volume comparison.

## Complete low-distance budget ladder

With d=(a−1)(b−1), the minimum read counts for distances 1,2,3,4 are respectively d, d+1, ab−1, ab. Recovery at distance one requires the missing support to be a forest. At d reads it must be a spanning tree, with no repeat. Distance two needs at least d+1 reads because any one reading could be deleted while retaining injectivity on the d-dimensional tile.

At d+1, a repeated cell would leave at most d distinct cells, thus exactly d and a spanning missing tree if recoverable. Each singleton pin then closes its own fundamental tree cycle of weight one. There is more than one singleton to choose, so a repeat cannot attain distance two at this budget. With distinct pins a recoverable design has distance two or more exactly when the missing forest is a star forest: a path of length three in the forest closes to a rectangle with a sole pin; conversely removing the sole pin from any one-pin cycle would give a missing path of at least three edges. With a+b−2 missing edges, such a star forest has exactly two components. For a,b≥3 they must be two nontrivial stars with opposite-side centers, covering all leaves except the other center. Hence there are exactly ab labelled designs attaining the optimal detection budget d+1, all without repeats. For the Singer tile, this gives exactly 21 optimal thirteen-read detection banks, compared to 273 twenty-read one-error-correction banks under the repeated-reading convention.
