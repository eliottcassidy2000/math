# The half-density zero-target CRT banks are signed Ferrers diagrams

The [opposite-pair sector result](https://github.com/eliottcassidy2000/math/commit/2833fa94d21a618f5327253d8a9569bd1b091337) fills the four-slot zero target above half density by choosing a global opposite pair. Exactly at half there is a richer classification. Work on the **unit core** modulo two distinct primes p,q>3, or two independent odd fields of characteristic >3, with target both index sum and (depressed) cubic sum zero. An index label is (x,y) with x,y nonzero. Repeated labels may be lifted to distinct positive indices using a periodic bank. For powers p^a,q^b and a bank pulled back from these unit labels, the same classification holds for the zero target at full precision.

**Theorem.** A bank of half the unit labels avoids the four-slot zero target exactly when it has the following form:
1. At every pair of magnitudes it chooses either a full sign row or a full sign column in the four-vertex sign square.
2. Each magnitude chooses one consistent sign in all squares it owns.
3. The ownership matrix is Ferrers: its row-neighborhoods are nested, or equivalently it contains no alternating 2×2 checkerboard.

Thus this is a signed acyclic orientation of a complete bipartite graph. It is neither the condition that both unsigned projections avoid zero nor a bare global antipodal condition. It is the extra rectangle test that supplies the direction.

## Proof

On any one local factor the four indices must pair into opposite pairs. Indeed, with sum zero the cubic sum is −3(x_1+x_2)(x_1+x_3)(x_2+x_3). If the bank contains a global opposite pair, use that pair twice at distinct physical indices. So an avoiding half-bank selects exactly one from each pair under simultaneous sign reversal. Within a fixed magnitude square these pairs are the two diagonals; the two retained cells must be adjacent. This is precisely an owned sign row or column.

If a row magnitude owns two squares with opposite row signs, use the two cells in each owned square with both signs of its other coordinate. This gives four labels: the row coordinate balances between the two squares, and both column magnitudes balance independently. The reverse argument works for a column. Therefore owners have consistent signs in an avoiding bank.

Now consider any four-slot solution and choose an opposite pairing at each prime. If the pairings agree, it contains a globally opposite pair, excluded already. If they differ, relabeling the four positions gives a rectangle of magnitude labels (a,b),(a,c),(d,b),(d,c): rows are paired at the first prime, columns at the second. Magnitudes may repeat. With consistent owner signs, no row can own both its cells in this rectangle (both would force the same sign on one opposite pair), and no column can own both of its cells. This forces exactly one row-owned cell in each row and column, i.e. a checkerboard. Repeated magnitudes cannot give that ownership pattern. Conversely on any checkerboard every row pair has one forced sign and one free sign, as does every column pair, so take the other signs to be opposite. This yields an allowed solution. Absence of checkerboards is exactly nesting of the binary row neighborhoods. Equivalently orient the bipartite edges toward the deciding convention (owner sends to nonowner); a shortest directed cycle of length >4 would have a chord splitting it into a shorter directed cycle, so acyclicity is equivalent.

All these local pairings lift modulo prime powers for a bank pulled back from the unit labels: choose lifts for one of each local pair and take its literal negative for the other. Then take CRT representatives and, if necessary, different period copies. Conversely an exact congruence solution reduces to a qualifying tuple mod p,q, so the criterion remains exact.

## Counting the labelled banks

Let m=(p−1)/2 and n=(q−1)/2 be the numbers of magnitudes. A Ferrers orientation contributes 2^(m+n−s) banks, with s its number of sinks (the vertices owning no square). The orientation has a unique sequence of maximal source layers, alternating between sides; sinks are exactly the final layer. Nonfinal row layers therefore have exponential weight A=e^(2x)−1, nonfinal column layers B=e^(2y)−1. The final row and column weights are a=e^x−1 and b=e^y−1. For m,n≥1 the exponential generating function for avoiding half-banks is
```text
[a B(1+A) + b A(1+B)] / (1−AB).
```
This is just the two possible ending sides of a nonempty alternating layer sequence with at least two layers. For example the counts at (m,n)=(1,1),(1,2),(2,2),(2,3),(3,3) are 4,14,104,644,6640, respectively, by the formula or counting nested matrices.

## Including the zero axes

In the full residue product F_p×F_q (not the unit core), the maximum avoiding bank has (pq−1)/2 labels: the origin must be excluded, and at most one member of each other global opposite pair is allowed. At equality every such pair is represented. Treat 0 as a sentinel magnitude on each side. Each axis pair (±a,0) forces an owned sign at row a, and each (0,±b) forces an owned sign at column b. The inconsistency witness above still works when one of two magnitude labels is zero: its two physical indices can use the same residue in different periods. Thus every extreme bank is obtained from a Ferrers orientation of the nonzero magnitudes by choosing one sign at **every** nonzero magnitude, also those that were sinks in the unit-core theorem. Conversely adding the axes consistently cannot create a forbidden rectangle: a zero row has both cells column-owned, forcing the other row to own both cells if the rectangle is to balance, which its consistent sign prohibits. The zero-column case is dual, and a rectangle using both zero axes at their intersection would contain the excluded origin. Thus the count on the full group is 2^(m+n) times the labelled Ferrers-orientation count.

## Three-factor microcosm

For three nonzero magnitudes fixed in a single sign cube, avoiding global opposites makes a half-bank one of 16 antipodal transversals. These split exactly into six coordinate half-cubes, eight radius-one corner stars, and two parity tetrahedra. A coordinate half-cube cannot balance its fixed sign; a star cannot balance all coordinates across four choices, since total Hamming distance to its center is at most four, not the six required. Each parity tetrahedron is balanced, so its four labels give a zero target. This describes only the single-cube microcosm, not a classification across many sign cubes in three factors.

The [same physical CRT chart problem](https://github.com/eliottcassidy2000/math/commit/e0319923ac818349fcf81ced00df1bfc2925788c), [Pascal retraction's affine Boolean fibers](https://github.com/eliottcassidy2000/math/commit/68f722d8f72865c09da8369b1906584f1a838f9e), and the [four-vertex Artin lattice](https://github.com/eliottcassidy2000/math/commit/77bd0a57b450b950b1d88f2fcff0908f847a4b96) all use binary signs but here the Ferrers diagram is forced by two *different* opposite-pair partitions. This is an exact local classification, not a positive-index bound or a general-target classification.
