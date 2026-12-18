# At a prime center the positive integral Pollock move graph is a matching

Fix four positive shifted tetrahedral indices and mark the fifth as a singleton. Write the four companions as
```
m+( A+B+C)/2,  m+( A−B−C)/2,
m+(−A+B−C)/2, m+(−A−B+C)/2.
```
This is the Hadamard tetrahedron frame of the [Petersen pairing chart](https://github.com/eliottcassidy2000/math/blob/7276ee092d9a83fc99f497d21a6d77f7f35dc5f3/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md). Fixing m and the target fixes m(A²+B²+C²)+ABC. Its three formal Vieta moves include C′=−AB/m−C, and cyclic variants. Identify packets that differ only by permuting the four companions. With m an **odd prime**, every vertex in the graph of nontrivial positive integral Vieta moves has degree at most one. At every prime m≥7 the bound is attained. In contrast the graph really has degree-three vertices at square centers m=p² for every prime p≥11.

## Positivity and exact integrality

For integral m, A,B,C are integers, and the four companions are integers iff A+B+C is even. Indeed the inverse Hadamard form gives A=(x₁+x₂)−2m and similarly for B,C. For an already integral packet the move changing C is integral iff AB/m is an even integer. It is nontrivial only if both fixed coordinates are nonzero, since fixing a zero makes the move equivalent to flipping that zero and one other sign, just a permutation.

Normalize (x,y,z)=(A,B,C)/m and put R=2−2/m. The constraints making all companions at least one are exactly
```
−R+|x+y| ≤ z ≤ R−|x−y|.
```
The move reflects z about −xy/2. For the fixed x,y there is a real z with both packets positive iff |x|+|y|+|xy|/2≤R, by intersecting that interval with its reflection. This is separate from integrality and from feasibility of a specified given z. In the negative-product chamber, an allowed integer move of the largest absolute coordinate always preserves positivity and strictly decreases its magnitude. To see this, flip an even number of signs to write x=a≥0,y=b≥0,z=−c<0 with c largest. Then a+b+c≤R, the entire interval [−c,c] is positive in this sense, and z′=c−ab is strictly between −c and c, since 0<ab≤c²<2c. Integrality is the additional gate.

## Prime collapse

At m=p odd prime, positivity of the original companions gives |A|,|B|,|C|≤2p−2. Thus nonzero multiples of p in the frame can only be ±p. A genuine move needs a multiple of p in its fixed pair. If just one coordinate is such a multiple, it is odd, so the other two have opposite parity. At most one of them can serve as the even fixed factor needed for AB/p to be even. If two coordinates are multiples of p, even sign flips allow us to write their normalized values as x=y=1. Positivity then forces z≥2/m>0. A move changing z is impossible by the interval-overlap test for x=y=1. A move changing x would send it to −1−z, below the allowed lower endpoint −R+1+z; similarly for y. Three coordinates equal to ±p are already excluded by the even-sum integrality condition. This exhausts the cases.

For sharpness take A=p,B=2,C=1. Changing C to −3 is integral and both packets are positive at p≥7. Their largest companion values differ, so this is a genuine edge. For degree three at square center m=p², take (A,B,C)=(2p,4p,6p); each pair product is an even multiple of m. The largest possible absolute coordinate sum after a move is at most 12p+24, which is smaller than 2p²−2 when p≥11, ensuring positivity. The three absolute profiles are distinct, hence the three neighbors are not identified by companion permutation.

This gives an exact arithmetic restriction on the formal three-child tree: the real or rational Vieta operation is not a three-way recursion on positive integer Pollock packets at prime centers. Composite centers open all three moves, but the result does not say that one such orbit visits every target (Vieta moves keep the target fixed) or that the Pollock conjecture follows.
