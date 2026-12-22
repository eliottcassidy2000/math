# The local pentagon law pairs direct returns

Use the named route semantics in [the reciprocal-center compiler](https://github.com/eliottcassidy2000/math/commit/46e279dc4bc171fc09e5667c96bc7b3c668f8415). Assume a square-free fully pinched cubic component. A direct return is one whose forced terminal pair is an actual low closer, rather than an extra high center. It is supported on a pentagon.

Fix a pentagon C with edges e_0,...,e_4 cyclically. Put b_i=1 when the two C edges adjacent to e_i are actually matched across e_i, and b_i=0 otherwise. A direct return starting at e_i with orientation d=±1 stays on C exactly when
```
(b_(i+d), b_(i+2d), b_(i+4d)) = (0,1,1).
```
Indeed at the first connector it uses the opposite pairing, at the second it uses the named matching, and the final closing connector must use the matching. Girth five means all direct returns belong to exactly one pentagon; closing connectors for a pair of disjoint corners are unique, since two would give a square.

**Law.** Each pentagon carries either zero or two direct returns, with the two rooted on distinct edges. The exact distribution over the 32 words is 12 zero, 20 two. For weight 2, the two ones must be nonadjacent, and both directed tests are then satisfied (five words). At weight 3, choose the two zeros; if adjacent, the two orientations at the zero blocks start on distinct edges and both pass; if nonadjacent again both pass (ten words; directly check representatives 00111 and 01011). At weight 4, the unique zero determines the first connector and both orientations work (five words). Weight 0,1,5 and the remaining weight-two adjacent pattern yield zero. These are the only dihedral classes. In the weight-two and weight-three cases the two roots are adjacent edges of C; in the weight-four case their cyclic edge distance is two. This follows by testing representatives 10100,00111,01011,01111 in the displayed three-bit rule. A root cannot support both orientations because the same neighboring bit would be required to be both 0 and 1.

Consequently one can build a loopless multigraph on physical corners whose edges are active pentagons, joining the two direct-return roots. The remaining four minus its degree at a corner counts its extra-center returns. In particular the total number of extra-center routes is even. Every corner with zero extra-center routes already has four distinct pentagons rooted there. This is a new exact count constraint on the broader square-free family, not proof of the stronger independent-pentagon overlap or of selector existence.

Archive transfers: [closest-coclique pentagon census](https://github.com/eliottcassidy2000/math/commit/91280de5a21d24d053dfe511dffa4afc7cd9e0ed), [fixed run numbers in Rule 150](https://github.com/eliottcassidy2000/math/commit/48c1a3f8aa571353396e5a3dfba3b76b2243b12d), [rooted and cycle cubes with ordinary curvature](https://github.com/eliottcassidy2000/math/commit/db40a81e378eeb6aa15d99a7e2ef7d8764c59aa1).
