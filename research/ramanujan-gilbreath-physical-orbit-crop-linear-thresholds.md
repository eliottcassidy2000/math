# Linear crop thresholds for noncentral physical starts under order 3 and 4

The [small-crop subgroup pin](https://github.com/eliottcassidy2000/math/blob/e57917446581ce650a64e42a383770e92a2c604f/research/weil-gilbreath-multiplier-subgroups-physical-start-crop.md) forces the common physical start to −35 at bounded crop. What is the first scale at which a *different* common start can exist? For a subgroup of order 3, each phase needs flat deficit **p/3+O(√p)**; for order 4 it needs **p/2+O(√p)**. Thus the minimum total number of flat marks removed from the two reference phases is **2p/3+O(√p)** or **p+O(√p)** respectively. The upper bounds hold for every fixed nonzero shift a, uniformly in a. The problem is local modular admission, not consecutive-prime realization.

## Lower bounds

Write the flat-hole interval as [−D,5] in integer representatives, where D=d−6 for a phase of deficit d. If x is the common physical start, its normalized label is t=−(x+35)/a. The subgroup condition asks that the entire multiplicative orbit tJ lie in both intervals. A noncentral x means t≠0. We may assume D<p−6, since larger values are already beyond the lower bounds.

For an order-three orbit, the three integer representatives sum to a multiple of p. The sum is at most 15. If it is zero, the sum of the positive representatives equals the sum of the absolute negative representatives and is at most 1+2+3+4+5=15. Their sum of squares is then positive and at most 15²+(1²+2²+3²+4²+5²)=280. But modulo p the subgroup sum of squares vanishes. For p>280 the sum must therefore be ≤−p. The three distinct representatives are at least −D,−D+1,−D+2, so 3D≥p+3.

For an order-four orbit, the labels come in two pairs of opposites. If a pair uses any positive representative, its counterpart must be the exact negative and each has magnitude at most 5. Both pairs cannot be this small for p>50, since their squares satisfy u²+v²=0 mod p and the integer sum would be positive and ≤50. Thus at least one pair has two negative representatives summing to −p. They are distinct, so 2D≥p+1.

## Matching upper bounds: a short rotating lattice vector

For order three choose ω of order three and take the determinant-p lattice of pairs (u,v) satisfying v=ωu mod p. The map A(u,v)=(v,−u−v) preserves it, has no real eigenvectors, and maps a vector's coordinates to sums of at most two old coordinates. For order four use ω of order four and A(u,v)=(v,−u). The same properties hold.

Let s=ceil(√p). By pigeonholing the values of v−ωu on the grid [0,s]², there is a nonzero lattice vector w with both coordinates of magnitude at most s. The vectors w and Aw are independent. Rounding real coordinates in this two-vector basis puts a lattice point within 3s/2 in each coordinate of any real target. At least one of w,Aw has nonzero first coordinate; taking 22h+1 successive lattice points along that vector (h=3 or 4) gives distinct first-coordinate residues for all sufficiently large p and stays uniformly within (2+44h)s of the target in each coordinate.

For h=3 target (−p/3,−p/3). For every resulting pair (u,v), use −p−u−v for the third orbit label; it is congruent to ω²u and differs from −p/3 by at most (4+88h)s. For h=4 target (−p/2,−p/2), and the other two representatives are −p−u and −p−v. All labels are negative for sufficiently large p. In both cases choose the two deficits in their required classes modulo eight with hole intervals containing these entire neighborhoods, for example by taking each D at least ceil(p/h_eff)+400s, where h_eff=3 or 2, and rounding upward by at most seven marks.

The six head and five right-strip marks in each phase now give at most 22h excluded choices of the first residue u: each mark for one multiplier excludes exactly one normalized label before undoing that multiplier. The nonflat constraints are evaluated at the chosen crop, and do not need to remain the same when a crop changes. At least one of our 22h+1 distinct first residues survives, so x=−35−a u is a noncentral common physical start. This handles both end strips, not just the flat necessary condition.

## Why order six is different

For order six, discard for a moment the finitely many orbits containing a representative of magnitude ≤5. Each opposite pair must then be represented by two negatives. If D<2p/3, all six labels lie strictly between −2p/3 and −p/3, and the sum of any contained cubic suborbit lies strictly between −2p and −p, impossible. The cubic lattice construction near −p/3, together with the opposite representatives near −2p/3, gives the matching 2p/3+O(√p) upper bound outside the exceptional small-label possibilities. To turn that into an unrestricted minimum for order six one must also test the at most five exceptional orbits, those meeting {1,2,3,4,5} up to sign. The generic argument does not rule them out.

## Every fixed prime-power subgroup

Let h=ℓ^k>2 be a fixed prime power, and r=φ(h). Along primes supporting an order-h subgroup, the least total crop for a noncentral common physical start is
```
2p/ℓ + O_h(p^(1−1/r)).
```
In particular an order-nine subgroup has the same leading crop as order three, not one-third of it. The smallest prime subgroup forces the slope; the larger order changes the lattice error. As above the result holds uniformly for each nonzero shift.

For odd ℓ, apply the lower-bound sum and second-moment test to one orbit of the subgroup of order ℓ. With sum zero the positive mass is still at most 15, so the same 280 bound works independently of ℓ. Thus its distinct labels sum to ≤−p, forcing ℓD≥p+ℓ(ℓ−1)/2. If ℓ=2 and h≥4, use the earlier order-four lower bound.

For the upper bound put m=h/ℓ and use the first r=(ℓ−1)m coordinates of a nonzero orbit as an r-dimensional lattice:
```
L = { (u_0,...,u_(r−1)) in Z^r : u_j = ω^j u_0 mod p }.
```
It has index p^(r−1) and is preserved by the cyclotomic shift with characteristic polynomial Φ_h. A grid pigeonhole gives a nonzero lattice vector w of coordinate norm O(p^(1−1/r)). Its first r iterates under the cyclotomic shift form a rational basis: the minimal polynomial of any nonzero vector is Φ_h, by irreducibility. The iterate norms are still O_h(p^(1−1/r)). Round in their integer span near the constant target (−p/ℓ,...,−p/ℓ). Varying along a basis vector with nonzero first coordinate gives 22h+1 distinct first residues within the same error order.

In each of the m interleaved rows of orbit labels, the subgroup of order ℓ imposes the relation sum of ℓ coordinates =0 modulo p. Fill the last missing coordinate in that row as −p minus the integer sum of its ℓ−1 known entries. This reconstructs the final m coordinates, all still within O_h(p^(1−1/r)) of −p/ℓ. The common interval construction and avoidance of the at most 22h forbidden first residues from the heads and right strips are then unchanged.

The argument depends on the prime-power cyclotomic relation Φ_(ℓ^k)(X)=1+X^m+...+X^((ℓ−1)m), not on a blanket claim that arbitrary subgroup orders behave by their smallest prime.
