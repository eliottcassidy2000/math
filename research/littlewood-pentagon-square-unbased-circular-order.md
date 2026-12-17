# Removing the base frame loses the cut, not the circular order

In the [arbitrary ordered pentagon](https://github.com/eliottcassidy2000/abstract-structures/blob/558571391754e5ed4abe7d6a57f2717045a37891/research/carousel-pentagon-arbitrary-named-ordered-square.md), a based pentagon square records every pair comparison of an ordered list of independently named transports. Forget the base frame by passing to conjugacy in that particular two-step nilpotent register, but keep generator names. Over Z/4, two square returns are conjugate **if and only if their orders differ by a cyclic rotation**. Thus there are exactly (r−1)! classes for r names. Permitting arbitrary changes of the names is a separate operation.

Use coordinates (x,z) with z indexed by i<j and product
```
(x,z)(y,w) = (x+y, z+w+(x_i y_j)_(i<j)).
```
Let c_ij be 1 if i precedes j and 0 otherwise in the named linear order. The square of the product of the (e_i,0) has x=2·1 and z_ij=1+2c_ij. Conjugating by (v,u) shifts z_ij by 2(v_i−v_j), independently of u. On the bits c this is precisely toggling every comparison across the cut defined by the parities of v_i. In particular the triple expression
```
c_ij + c_jk − c_ik mod 2
```
is invariant for i<j<k. Equivalently, in the original central coordinates use z_ij+z_jk−z_ik mod 4; its two possibilities are 1 and 3. These are named triangular reads of the same pentagon return, not new transport loops.

To decode, use the named anchor 1 and read just the triples (1,i,j). The resulting bits give all pair comparisons in the unique representative order with 1 first. To see this, cyclically rotating a prefix P of a word to the end changes comparisons across P and its complement, and only there. That is exactly a conjugacy cut. Once 1 is first, c_1i=c_1j=1 and the triple expression becomes c_ij. Thus two conjugacy classes cannot have the same circular order unless they are the same class, and rotating the cut is always allowed. The same argument says which cut read is missing: retaining the class and the first label recovers the whole linear order; the r candidate starts are all possible. In binary precision one the square is already order-independent, so no quotient read can recover this invariant there.

For r=7 the based read distinguishes 5040 orders, while this conjugacy quotient distinguishes 720. Direct enumeration of the triple signatures agrees for r=2,…,8. The [six-vertex two-return case](https://github.com/eliottcassidy2000/math/blob/f6eec3429bfd86d84075f85cc1864ee60d15a32d/research/littlewood-six-vertex-carousel-two-returns-one-ordered-square.md) has only two possible orders and thus loses its entire order distinction without a base frame, even though the based returns can be different. For three or more labels there is a genuine orientation of the cyclic order. This fits the [Mac Lane versus mark distinction](https://github.com/eliottcassidy2000/math/blob/59c1381527ac1a07041fa374b896c88f038ee2f0/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md): rebracketing preserves the full ordered product, while forgetting a frame is a different quotient and has an exact information cost here. A scalar pressure translation is a further quotient and need not retain even the circular order.
