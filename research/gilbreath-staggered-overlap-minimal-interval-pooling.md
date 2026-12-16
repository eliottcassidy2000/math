# Optimal staggered pooling of a Gilbreath overlap row

This answers the overlap-pooling question without mixing endpoint leakage with interior loss. It reconstructs a finite cone apex (or a residue) from prescribed reports; it does not prove the all-depth Gilbreath conjecture. Related archive: [positive Pascal carry cones](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/gilbreath-positive-pascal-carry-cones.md) and [tournament XOR/Rule 90 overlap](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/four-vertex-tournament-xor-rule90-overlap.md).

For a nonnegative seed row a of length N, let a(t+1,i)=|a(t,i+1)−a(t,i)| and x(t,i)=min(a(t,i),a(t,i+1)). The arithmetic identity |a−b|=a+b−2min(a,b) and Pascal's rule give the exact telescoping:
`a(N−1,0)=sum_i C(N−1,i)a(0,i)−2 sum_{t=0}^{N−2} sum_i C(N−2−t,i)x(t,i).`
In particular endpoints are not separate unknowns at every depth: the Pascal weights already carry them into the next interval.

## Which interval probes are necessary?

In one overlap row of length m+1, put w_i=C(m,i) and extend by w_(-1)=w_(m+1)=0. To recover its weighted sum modulo q from interval-sum queries modulo q, the exact optimum in the one-row model is
`(1/2)·#{0≤j≤m+1 : w_j−w_(j−1) ≠ 0 mod q}.`
The same holds integrally with exact queries, and adaptive selection cannot improve the worst case.

Use prefix potentials H_j=sum_{i<j}x_i. The desired functional on the potentials has coefficients c_j=w_(j−1)−w_j, which sum to zero. Each interval report is a difference between two potentials. The query graph recovers the desired functional iff each connected component has coefficient sum zero. Necessity follows by adding an arbitrary constant to every potential in a nonanchored component, leaving all query answers unchanged. The component containing H_0 is anchored; its sum is forced by the other component sums. Sufficiency follows by reading potentials relative to any component anchor. The same argument on the zero transcript is a lower bound for adaptive reads. Every address with nonzero c_j must be incident to a queried edge, giving the lower bound of half their number. Reflection j↦m+1−j pairs opposite c_j, so one interval across each nonzero mirror pair gives the optimum. These are nested centered intervals even though the cone may be anchored on an outside wall.

The lower bound treats row overlaps as arbitrary; modulo q they really can have arbitrary residues in one row: choose strictly increasing nonnegative representatives for all desired overlaps and append a larger final entry. For integral adaptive queries the lower bound can instead run on any strictly increasing positive row and make unit-sized potential shifts, spacing the entries enough to preserve strict order. No joint optimality across dependent rows is claimed.

## Binary specialization and the prime wall

At q=2, the jump vector is itself the coefficient row of (1+T)^(m+1). By the binary product expansion it has 2^popcount(m+1) nonzero addresses. The optimum is therefore 2^(popcount(m+1)−1). A cone of seed length 2^r has ((3^r)−1)/2 such queries in total if the rows are independently encoded: summing the optimum over 1≤m+1≤2^r−1 counts the nonempty binary index set with a factor 2 per occupied digit. This gives the apex mod 4 once the seed row is known.

For the actual prime-gap cone begun with the first differences at 2, each row has an odd leftmost entry and even entries everywhere else. Thus each overlap row is even except possibly x(t,0). Knowing this promise, **one overlap-parity report per nonempty row** suffices, regardless of its width: any interval containing the leftmost overlap reads exactly its parity. That parity equals one precisely when the odd wall entry is smaller than its even neighbor. The telescope therefore recovers the apex mod 4 from the XOR of these order bits and the known weighted seed. It does not recover the integer height from those bits alone.

## A power-of-two width has a sharp two-digit jump

Take an overlap row of length n=2^r (r≥1), so the weights are C(n−1,i). The jump at j is
`C(n−1,j)−C(n−1,j−1) = ((n−2j)/n) C(n,j).`
Endpoint jumps are units; the central jump at j=n/2 is zero. Every other interior jump has **exactly** valuation one: if b=v₂(j) then b≤r−2, v₂(n−2j)=b+1, and v₂(C(n,j))=r−b. The last identity follows from C(n,j)=(n/j) C(n−1,j−1) and the fact that all coefficients in row n−1 are odd. Hence one interval report suffices mod 2, but **n/2 are necessary and sufficient mod 4**, and the same n/2 suffice even for exact integer recovery in this row model. Since overlap loss enters the apex multiplied by 2, the cliff is between mod 4 and mod 8 for the apex contribution. It is a lower bound for arbitrary one-row overlaps, not for an actual prime row with all its side information.


## Prime parity postpones the width cliff by one digit

At power-of-two width, all weights are odd and the first is 1. If every overlap except the first is even, the weighted sum equals the whole-row sum mod 4: each correction away from the wall is a product of two even numbers. Thus one overlap report gives this row's contribution to the apex modulo 8 with no half-gap residue reads. For the overlap sum mod 8, this parity promise alone requires n/2 raw interval reports in the worst case. Restrict to all-even x_i=2y_i and divide by 2 to get the unrestricted mod-4 lower bound. The n/2 exact symmetric intervals attain it. Thus in this promise model the cost cliff is between apex mod 8 and mod 16, not between mod 4 and mod 8. Real cones may supply additional adjacent parity or earlier-row information, for which this lower bound does not apply.
