# Exact multiplicities of the persistent Pollock corner aliases

The [first corner collision](gauss-pollock-corner-first-height-alias.md) occurs at slope 364. All subsequent persistent collisions have a short exact census. Here "persistent" means two fixed wall-distance pairs (u,v) share the same affine loss (2u+18v)a−(u²+3v²), for sufficiently large centers a. As in the [integer fence](euler-pollock-linear-corner-fence-distinct-terms.md), retain four distinct nonzero terms.

Write L=u+9v. Unequal pairs on that slope have equal constants iff 14(v+v')=3L. Thus L=14k, k≥1, and v+v'=3k. Label the pair so v<v' and put d=v'−v. Then the two wall-distance pairs are
```
((k+9d)/2, (3k−d)/2), ((k−9d)/2, (3k+d)/2).
```
Precisely the values
```
1 ≤ d ≤ floor((k−4)/9),    d ≡ k (mod 2)
```
work. The smaller u is at least 2 by the upper bound on d; both v values are then also at least 2. Same parity within each packet follows from u+9v=14k. Neither packet can have u=v: the only positive candidate would be d=k/5, beyond the upper bound. The two large terms in the quartet are distinct from the two wall-distance terms for sufficiently large a. Every such d gives a different intercept because
```
u²+3v² = 7(k²+3d²).
```
Thus at loss slope 28k the exact number of doubled intercepts is the number of integers in the displayed range of the specified parity. There are no triples, and this multiplicity count grows as k/18+O(1). At k=13, d=1 gives the first alias and intercept 1204. For fixed k the formula is an affine-family census, not a bound on all collisions at a single small center.

The involution is literal geometry. In the scaled Euclidean coordinates (x,√3y), reflect across the ray from the origin to (a,3√3 a). In x,y coordinates that is the rational matrix
```
( x', y' ) = ((−13x+9y)/14, (3x+13y)/14).
```
It fixes the corner, preserves the norm, and implements the partner swap above. In the equal-parity lattice the reflection gives another equal-parity lattice point iff 14 divides x+9y: necessity comes from its first coordinate; conversely x+9y=14t implies x'=−13t+9y, y'=3t−y, which have the same parity. The two-adic seam is already included because x+9y is even. Near the corner it becomes exactly the slope condition 14|L. This distinguishes the marked reflected partner from generic Eisenstein unit orbits or unrelated representations of the norm.
