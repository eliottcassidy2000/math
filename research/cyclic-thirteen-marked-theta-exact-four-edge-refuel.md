# Exactly four new comparison positions refuel the marked theta

The [marked refuel lower bound](https://github.com/eliottcassidy2000/math/blob/39f33ddef8e06616cbc29c392baf7bed320b1dda/research/cyclic-thirteen-marked-theta-next-digit-refuel-obstruction.md) now has matching witnesses. Retain the exact theta's mod-9 comparison table, preserve the zero M3c scores, and demand three planes modulo 27. **Four new edges are necessary and sufficient.** Exactly two four-edge extensions work for this marked mod-9 table, with unique next coefficients.

The first extension adds 1 to the coefficients of (1,11),(2,5),(4,11),(5,10), and adjusts old edges by
```
(0,4):1 (0,9):1 (0,10):1 (1,6):2
(2,10):1 (2,11):1 (6,12):2 (9,12):1
```
The second adds (3,7):1 (3,10):2 (4,7):2 (9,10):2, and adjusts old edges by
```
(0,9):2 (0,10):1 (1,4):2 (1,6):1 (2,10):1
(2,11):2 (6,12):1 (9,11):1 (9,12):2
```
Each coefficient is an increment times 9 on the upper entry, negated on the transpose. Coefficients are stated mod 3. If literal integer row sums zero are desired, choose signed representatives, then repair the row sums by adding multiples of 3 to these coefficients along a spanning tree in the edited graph. The residual row sum at each vertex is divisible by 3 and sums to zero in each component, so tree elimination does this without any new comparison positions and without changing the mod-27 matrix.

**Exact small replay.** Use the 34-entry column and target T from the cited lower bound. The ten original columns have rank ten. Reduce all 68 new columns and the target by that ten-column span. Store the 4·binom(68,2)=9,112 coefficient-weighted two-column sums in a map. For each pair sum, look up its complement to the reduced target and require four distinct edges. Remove duplicate orderings. The remaining supports and coefficients are exactly the two displayed here. Reinstating the old columns by elimination yields their unique coefficients, and substitution checks the original 34 equations. This is an exact continuation for the specified mod-9 witness, not a classification of arbitrary mod-27 repairs.
