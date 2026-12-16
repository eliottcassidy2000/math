# The squared Collatz wheel reads a time centroid without knowing the total duration

The [unequal ternary macro construction](https://github.com/eliottcassidy2000/math/blob/05a092e77c645b19b5119076e127cc750797f2b4/research/collatz-ternary-break-counter-common-modulus-unequal-macros.md) recovers a break count modulo Q, insensitive to all completed macro lengths. The [fixed-clock squared wheel](https://github.com/eliottcassidy2000/math/blob/fe1dd0195475903a079849e743d02d9bc3e27731/research/collatz-slope-one-square-reads-macro-centroid.md) reads position. The two combine if the starting representative is centered at the neutral core's fixed point.

Use q=243/2048, Q=(2048^ell−243^ell)/1805, ell coprime to 95. Q is coprime to 2,3,5,19. The neutral core's fixed point in height coordinates is x_* = s·601/1805, a well-defined rational in the modular ring. Center the height by z=x−x_*. Put a=q^ell=1−Qκ where κ=1805/2048^ell is a unit, delta=s·1140/2048, and u=delta/q, again a unit. A macro with symbol i_j in {0,1,2}, followed by neutral padding to length h_j ell, acts by
```
z -> a^(h_j) (z+u i_j).
```
Let T=sum h_j and R_j=sum_(l>=j) h_l, i.e. the number of length-ell units from the start of macro j through the end. Then
```
z_end = a^T z_start + u sum_j i_j a^(R_j).
```

Modulo Q the usual receipt gives S=sum i_j. Impose the single starting condition **z_start=0 mod Q**. This is compatible with every finite dyadic parity word by CRT, since the neutral fixed point denominator is invertible modulo Q. Modulo Q², the unknown total duration term now disappears from the change of the starting contribution: a^T z_start≡z_start. Therefore
```
(z_end − z_start − u S)/(-Q κ u) = sum_j i_j R_j   mod Q.
```
The quotient is computed only after subtracting S; it is an exact division by Q in the residue calculation. If Q exceeds known upper bounds on S and on the weighted elapsed positions, the original integer statistics are recovered. For a bound T<=M (with individual h_j and actual T unknown), it suffices that Q>2M² since h_j>=1 and i_j<=2. One ending read modulo Q² and the starting receipt now give an exact **time** centroid, not merely a histogram, with O(log M) bits. The clocks here are length-ell core units.

If ordinal macro index is desired instead of elapsed time, a variant is to require every allowed h_j≡1 mod Q. Then R_j≡H−j+1 mod Q even though the actual lengths may differ, where H is the macro count. With Q chosen above the ordinal moment bound, the same receipt reads the exact weighted reverse macro index. This latter variant restricts the lengths severely; it is not a claim to recover ordinal order from arbitrary mixed durations. Neither variant determines the whole itinerary.

These are finite schedules with a named modular start, not a theorem about an escaping orbit. The point of centering is exact: the neutral fixed-point frame kills the first-layer contamination from an unreported total duration.
