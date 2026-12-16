# Cap four: an exact maximal-colour kernel and an odd-wall reset

The [cap-three first-turn kernel](https://github.com/eliottcassidy2000/math/blob/da1746111fdf65659b9ef683b8d210bde0ade93e/research/gilbreath-cap-three-first-turn-pascal-kernel.md) cannot use its old mask at cap four: (0,1,0) and (4,1,0) agree on parity and the intermediate 1/2 mask, yet their apices are 0 and 2. Width three is least, since a 0/4 swap cannot affect a top two or the two marker of a single difference.

**Any cap C.** Height C can occur only if the entire top ancestor interval belongs to {0,C}. Indeed trace a parent of height C; the sibling must be zero. By induction the marked parent's interval is pure. The sibling interval has just one new site. If that site has height strictly between 0 and C, its unique extreme descendant stays strictly between 0 and C under subtraction against 0 or C. That sibling would not be zero. On a pure interval the maximal-colour bit is exactly Pascal XOR of the top C marks.

**Cap four.** Let q=floor(X/2) mod 2 and H=[X=4]. For equal parent parity the output q is the XOR of the parent q bits, since sign does not affect the second bit of an even number. For an odd parent O and an even parent E the exact rule is q(child)=(q(O) AND NOT q(E)) XOR H(E): E=0 copies, E=2 erases, E=4 flips. H is supplied by the previous kernel. The identities were verified against all 2,187,500 cells from words of length seven. An even cell with q=1 has true value two, not merely a congruent possible value.

**Odd wall.** Start with a single odd anchor on the left and only even sites on its right. Let j be the first positive top index of a two, or infinity. The left edge remains odd. Before depth j its siblings are zero or four, and the Pascal contributions of the top four marks sum (hockey-stick) to the exact wall bit
```
q_t = q_0 XOR sum modulo 2 of [top(i)=4] binom(t,i), 1≤i≤t<j.
```
At depth j the sibling is two: its scaled parity has a single extreme input two with coefficient one. Every subsequent sibling is missing the four marker, since its interval contains that same two. Thus the boundary becomes exactly one at depth j and stays one, although it may have visited one earlier. The right wall is the reflected result.

This extends the [Gilbreath exact collar](gilbreath-collar-sharp-boundary-read-and-consecutive-prime-holes.md) and borrows the distinction between first forced event and terminal coincidence from the [Collatz first-hit frontier](collatz-after-ascent-signed-joins-ferrers-boundary.md). None of these arguments bounds the actual prime-gap array by four.
