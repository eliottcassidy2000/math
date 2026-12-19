# Only 23 in the 7 mod 8 prime lane for two disjoint-endpoint reversals

Apply [Littlewood's exact crossed/nested formulas](https://github.com/eliottcassidy2000/math/blob/7a5af608d5cf16657ebeb136dd3625fb074b6b31/research/littlewood-chan-pak-two-reversed-arcs-crossed-nested-exact-count.md). Among tournaments made by reversing exactly two arcs of a transitive order on **four distinct endpoints**, the only prime Hamilton-path count congruent to 7 mod 8 is **23**. In fact the complete list of full counts in that residue from this family is {15,23}. This is an all-size exclusion for the family, not a restriction on general tournaments or a Chan–Pak solution. Unreversed exterior vertices do not affect the count.

Write the three consecutive gap sizes as x,y,z and put s=x+z. For crossed chords:
- If x,z≥1, every nonconstant term is a multiple of four, so the count is never 7 mod 8.
- If x=z=0, the count is 2^(y+2)+2·3^y−1, never 7 mod 8.
- Otherwise by reflection take x=0<z. The formula reduces to
```
1 + 2^(y+1) + 2^z(2^(y+1)−1+2·3^y).
```
The bracket is odd. For z≥3 the residue is never 7. For z=2 it is 7 exactly at y=0, giving 15. For z=1 it is 3+3·2^(y+1) mod 8, equal to 7 exactly at y=1, giving 23.

For nested chords, y=0 gives 1+2^(s+2). If y≥1 the count is
```
1+2^y+2^(s+1)(2^(y+1)−1+3^y).
```
If y is even the bracket is 0 mod 4. If y is odd the bracket is 2 mod 4, so the only way to get 7 mod 8 is y=1,s=0, yielding 15. A further sieve for y>0: modulo 3 all odd y give zero, and for even y the count is zero exactly when s is odd. Thus the nested prime search can drop those full infinite subfamilies.

Finally, if the reversed intervals are disjoint the counts multiply. Each single-arc factor is 1 for a consecutive pair or 1+2^k with k≥1 for a nonconsecutive pair (choose which of the intervening vertices precede the jump). Their product cannot be a 7 mod 8 prime: a prime requires one factor 1 and the other single-jump factor, which never has residue 7; in fact products of the available residues 1 and 5, or 3 for k=1, can give 7 (for example 3·5=15), but no counts other than 15 arise in that residue from disjoint intervals because the only factors with residues 3 and 5 are exactly 3 and 5. All three endpoint geometries are covered.

Checked the reduction by evaluating both closed forms for all triples through x,y,z≤40, including the two exceptional crossed patterns and the single nested one. Shared-endpoint jumps are outside the assertion.
