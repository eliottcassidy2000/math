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

## Exact degree cutoff at all odd squarefree means

Let m be odd and squarefree. The maximum degree is min(ω(m),3), except that m=3 and 5 have only isolated vertices; m=1 also has degree zero. For three nontrivial moves all A,B,C must be nonzero and every product must be divisible by 2m. Since A+B+C is even, this forces all three even. Write them as 2a,2b,2c. Each nonzero |a|,|b|,|c|<m omits at least one prime factor of squarefree m, and no prime can be omitted by two coordinates. Hence degree three forces at least three prime factors.

Conversely if p<q<r are three odd primes dividing m, take normalized x=2/p,y=2/q,z=2/r. Pair divisibility holds. After any of the three moves the sum of absolute normalized coordinates is at most 2/3+2/5+2/7+4/15<R, so all remain positive. The changed magnitude cannot equal either of the two other original magnitudes: e.g. 2/p+4/(qr)=2/q would force r|2p. The three resulting profiles are distinct. For exactly two prime factors p<q, take (x,y,z)=(2/p,2/q,−4/q). The original absolute sum is at most 2/3+6/5≤2−2/m (equality is allowed at m=15). Both moves changing y or z are integral by divisibility and do not increase the absolute sum; their new absolute magnitudes are |8/p−2|/q and 4(1−1/p)/q. Neither equals one of the other two original magnitudes, and neither returns its original magnitude, so both neighbors are genuine and distinct. Three moves are impossible by the omitted-prime obstruction. For p=3 or 5, with fixed normalized coordinate |x|=1 the smallest nonzero even other factor has |y|=2/p; interval overlap requires p≥5 and is a single reflection-fixed point at equality p=5. The preceding prime analysis completes the formula.

## A six-step rail and an actual three-cycle

Fix a rational normalized axis x with |x|<2 and alternate the y,z moves. The two-step linear map on (y,z) has determinant one and trace x²−2. A nonzero vector can be periodic only if a complex eigenvalue is a root of unity, so its trace must be an algebraic integer; rational trace is then integral. Thus rational x is 0 or ±1 if a nonzero period exists. At x=0 the lane is just sign flips. After even sign changes x=−1 reduces to x=1. Here the moves permute the three positions y,z,w=−y−z, giving a six-step ordered lane when they are distinct.

For x=1 that entire permutation orbit stays positive exactly when the diameter of the triple {y,z,w} is at most R−1: the constraints read |y−z|≤R−1 and |w|≤R+1. The diameter condition implies the second automatically since the triple has mean zero. All six ordered nodes are integral exactly when B,C and −B−C are even, forcing m even. For every even m≥12 take A=m and (B,C,−B−C)=(-4,-2,6). Diameter is 10/m≤R−1. Exchanging the two unmarked coordinates is a permutation of companions, and the three distinct absolute profiles are exactly the three choices of which of 2,4,6 to omit. Consequently the six-node ordered lane folds to a genuine three-cycle of unordered companion packets. This is a precise local degree-two cycle within the formal three-generator system, not a family of solutions for arbitrary N.

## No cubic subgraph occurs, at any positive integral center

The degree-three vertices at composite centers do not make a Petersen component. In fact the positive integral unordered mutation graph has no finite 3-regular subgraph and is therefore 2-degenerate. Suppose such a subgraph existed. Each vertex would admit all three distinct nontrivial moves within the subgraph. Lifting to its ordered tetrahedron frames preserves closure: permutation of the companions acts by permuting the three frame coordinates and by even sign changes, which intertwine the moves. The set of lifts is finite. Fix any coordinate of a lifted frame and alternate the other two involutions. Their product acts as a permutation on the finite subset with that coordinate fixed, so the orbit of its other two coordinates is periodic. Neither can both be zero at a degree-three vertex. The rational trace test therefore forces the fixed normalized coordinate to be 0 or ±1. Apply it to each coordinate. Zero precludes two nontrivial moves. If all absolute coordinates are one, the interval-overlap criterion rules out each pair of fixed coordinates because 1+1+1/2>R. Contradiction.

Thus the Petersen graph really indexes the available pairing charts; interpreting it as a finite cubic component of the positive integer Vieta dynamics is incorrect. True local trivalence is possible, but some boundary is unavoidable on every finite trivalent patch.

## Sharp nonperiodic half-axis lane, including the integer phase

At a mean m=2^k with k≥4, fix A=m/2 (normalized x=1/2), and count consecutive positive integral alternating moves on a nonstationary ordered lane of the other two coordinates. The exact maximum length is **2k−3**. This counts legal moves, not necessarily distinct unordered packets.

Let w₀,w₁,…,w_(L+1) be the succession of raw coordinates along a lane, so w_(i+1)=−w_i/2−w_(i−1). Since A is even, initial B,C have the same parity. Any legal first move forces its held raw coordinate to be divisible by four (the changed coordinate must keep its parity), hence both initial and all subsequent raw coordinates are even. Each interior point is minus twice the sum of its neighbors. By induction a point at distance d from the nearer end is divisible by 2^(d+1).

If a lane of length 2k−2 existed, the two central raw values would both be multiples of m. Positivity bounds their absolute values by 2m−2; after division by m they are therefore in {−1,0,1}. Both zero is the trivial stationary lane and is excluded when counting nontrivial moves. Two opposite nonzero signs violate positivity, since the negative-product chamber demands |x|+|y|+|z|≤2−2/m. Two equal nonzero signs violate that chamber on the very next move, which produces an adjacent pair of normalized magnitudes 1 and 3/2 with opposite signs. With exactly one zero, reverse the lane or flip both free signs to start the central pair at (0,1). The next three values are −1/2,−3/4,7/8. At the last adjacent pair, x+|y|+|z|=17/8>2, so positivity fails. All these indices are present for k≥4. A longer lane would have a sublane of this forbidden length.

For equality take a symmetric sequence starting at its central zero, with adjacent values ±m/2. Iterating k−1 places each way makes every value even: at distance j from the center its valuation is at least k−j, by induction in the recurrence. Each adjacent pair has invariant B²+C²+BC/2=m²/4, giving |B|+|C|≤sqrt(8/3)m/2. Adding |A|=m/2 still leaves less than 2m−2, so all four companion indices stay positive and integral. The 2k−1 terms give 2k−3 moves. The sharp loss is therefore two-adic precision of a *single shared* alternating address, not failure of the formal involution.
