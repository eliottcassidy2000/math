# All rank-two packet preservation: diameter and maximum branch depth

Extend the [two-packet determinant law](https://github.com/eliottcassidy2000/math/blob/ea14637cc83744556244405d5cc4f8843e07bade/research/cauchy-absolute-shtuka-two-lattice-clearances-and-determinant-obstruction.md) to any finite list of marked rank-two lattices, with each lattice truncated by its own allowed preservation clearance. Include the base vertex O in the resulting list. Let D be the diameter of the list in the rank-two lattice tree, choose a diameter segment, and let m be the maximum distance of a marked vertex from that segment. Put phi(p^0)=1. The index of the common stabilizer in GL_2(Z_p) at O is

    J = 1                                  if D=0;
    J = (p+1) p^(D-1) phi(p^m)             otherwise.

Its determinant image is the full unit group for m=0, and the units square modulo p^m for m>0. In particular the determinant image and the unconstrained index do not depend on which diameter segment was used. Equivalently m is the maximum, over marked triples, of their shortest tripod arm length (m=0 if there is no genuine tripod).

## The common stabilizer in one apartment

Pick a diameter endpoint x and the other endpoint y. Extend their segment to an apartment and choose coordinates making it the diagonal apartment. A basepoint on the segment at distance i from x sees the two off-diagonal entries of any element fixing x and y divisible, in the appropriate order, by p^i and p^(D-i). The diagonal entries remain unchanged in these local apartment bases. This is elementary lattice preservation for diagonal lattices and holds also at the endpoints, with one exponent zero.

For a marked vertex z off the segment, let its attachment point be at distance i from x and its off-segment depth be t. Distances from z to the two endpoints cannot exceed D, so t<=min(i,D-i). Its initial direction at the attachment point is neither apartment direction; in the local frame its length-t prefix is a primitive projective vector with both coordinates units modulo p^t. The off-diagonal entries already vanish modulo p^t. A diagonal matrix fixes this marked direction to depth t exactly when its two diagonal entries agree modulo p^t. Thus, relative to the diameter-pair stabilizer, all off-segment vertices together amount to the **single** congruence a=d mod p^m. The argument identifies the actual intersection group, not just its determinant image.

Working at endpoint x, the index of fixing y is the sphere size (p+1)p^(D-1). In that stabilizer the two diagonal entries range independently and uniformly over units (for D>0 the matrix is triangular modulo p); the extra congruence costs exactly phi(p^m). The index is the same at O: the intersection of the two full vertex stabilizers at O and x has the same index in either, since each sees the other in a sphere of the same radius. Unit determinant ensures that fixing a vertex fixes the corresponding lattice, not just the homothety class. The congruence gives the necessary determinant square class, and a diagonal return diag(a,d) with d/a=1 mod p^m realizes every such determinant.

For the intrinsic tripod description, choosing x,y and a vertex at depth m realizes shortest arm m. Conversely project any tripod center to the diameter. If the center is outside the diameter, at least two arms point away from it and can reach no farther than depth m; if on the diameter, at least one arm leaves it. In either case the shortest arm is at most m.

## Earlier comparisons, also for an arbitrary number of packets

For one earlier return, incorporate its separate overlap allowances by replacing each lattice L_i by the corresponding enlarged lattice intersected with the base lattice, as in the two-packet proof. The simultaneous comparison is exactly agreement of the two matrices on the intersection K of these replacements, in the row-vector formulation. Write their Smith exponents as (s_i,s_i+d_i) and their pairwise common path depths as c_ij. Then K has Smith exponents (S,T-S), where

    S = max( max_i s_i,  max_{i<j}( min(s_i+d_i,s_j+d_j)-c_ij ) ),
    T = max_{i,j} v_p([O:L_i intersect L_j]).

The first formula is the primitive-vector test: at trial valuation h, each lattice requires a direction prefix of depth max(0,s_i+d_i-h); these prefixes have a joint extension iff every pair is compatible. For the second, K^* is the sum of the dual lattices. Its determinant valuation is the minimum valuation of any nonzero 2-by-2 minor of the concatenated dual bases. Each such minor uses vectors from at most two packets. Dualizing turns that minimum into the stated maximum. Repeated indices in the maximum include the one-packet case. Thus no higher-order intersection determinant is needed in rank two.

In the probabilistic model, multiply the reciprocal of J by the comparison factors for each earlier return using (S,T-S), exactly as in the two-packet theorem. Prescribed determinants use the final square-mod-p^m subgroup and each earlier Smith coset, with the same conditional fiber factors as before. This concerns linear rank-two lattice transport, not an arithmetic Frobenius or absolute shtuka construction.
