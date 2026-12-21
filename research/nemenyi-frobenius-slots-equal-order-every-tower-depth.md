# At one initial group order, every tower depth from zero to a prescribed dyadic bound occurs

Use [the exact Frobenius-slot rung law](nemenyi-248-contact-third-rung-is-complete.md#a-partially-filled-scalar-slot-gives-arbitrarily-long-exact-towers) and [Hadamard's basin classification](hadamard-frobenius-slot-ordinary-tower-basin-classification.md). The two distinct order-36,864 futures in the checkerboard examples are not an isolated collision: **for every power of two L≥2, there are L+1 groups of one order with respective first complete rungs 0,1,…,L**. Each individual tower doubles until its own stopping point.

Take field degree r=21L and fix one tensor dimension d≥2 for all groups. Frobenius on F_(2^r) is a cyclic binary module with annihilator t^r−1 by the normal basis theorem. Its primary summands have annihilators p(t)^L, for the distinct irreducible factors p of t^21−1; a submodule of relative length i in such a primary has dimension i·deg p.

We need only three primary summands:

* t−1, of degree one;
* a factor of degree two of t³−1;
* a factor of degree three of t⁷−1.

The last two exist because 2 has respective orders two and three modulo 3 and 7. For a desired height j∈{0,…,L}, place length L−j in the first summand. Fill the second and third summands with lengths A,B satisfying **2A+3B=j+2**: take B=0 if j is even and B=1 if j is odd, and set A=(j+2−3B)/2. Both lengths lie in [0,L]. Take all other primary components empty. Then every chosen slot K_j has exactly the same binary dimension
$$
\dim K_j=L-j+2A+3B=L+2.
$$

The group order depends on K only through this dimension: the translation module, the tensor portion of the shear space and the two linear factors are otherwise fixed. The ordinary automorphism formula only enlarges the t−1 primary by one dimension per strict step; it leaves the other two unchanged because t−1 is invertible there. Hence the first complete rung of the group based on K_j is exactly j. The groups are pairwise nonisomorphic even without a chosen field or a named slot, since first complete rung is an abstract group invariant. For example field degree 84 already gives five groups of one order with heights 0,1,2,3,4.

This is a fixed-order comparison among explicitly constructed finite groups, not a proof of looping or a halting-problem encoding. The arithmetic choice of two static degrees, 2 and 3, compensates for every removed one-dimensional step without importing an additional automorphism: their different Frobenius primaries keep their lengths.
