# Composite projective Frobenius-gons and their only possible stabilizer

Extend [the prime-gon descent](kaczynski_prime_gon_semilinear_quotient_20261212.md). Let N>=5 be any odd integer. Over F_(2^N), take N distinct cyclically ordered projective directions, modulo projectivity and the dihedral action. The generator sigma is squaring. This note counts all geometric classes fixed by sigma and separately the nonfree ones. It does not claim arbitrary composite direction polygons satisfy extra determinant guards.

For k|N and k>1 put
    D_k = sum_(d|k) mu(k/d)(2^d+1),
    B_k = product_(j=0..N/k-1)(D_k-kj) / 6.
Use zero when the available orbits are insufficient. Set B_1=0. Then the total number of Frobenius-fixed geometric classes is
    (1/(2N)) sum_(k|N) phi(k) B_k.

## Where composite lengths differ

Every such class has geometric stabilizer either trivial or exactly the subgroup of rotations of order 3. This latter case occurs only if 3|N. Put C_1=0; when 3|N, define for k>1:
* If 3 does not divide k, C_k = product_(j=0..N/(3k)-1)(D_k-3kj)/3.
* If 3 divides k, put E_k = sum_(d|k, d does not divide k/3) mu(k/d)(2^(d/3)+1), and C_k = product_(j=0..N/k-1)(E_k-kj)/3.

The number with stabilizer of order 3 is (1/(2N)) sum_(k|N) phi(k) C_k. At N=9 there are 28 classes, including one nonfree class. At N=15 there are 1788, including four nonfree classes. Prime lengths give the earlier formula with no stabilizers.

## Descent and literal counting

Fix a rotation g of order k. The equation sigma x=g x in projective tuple space implies sigma^k x=x. Normalize three slots, putting the tuple over F_(2^k). A semilinear operator implementing g has k-th power the identity since it fixes all slots; in characteristic two lift uniquely with determinant one. Finite-field descent transports it to pure Frobenius. Thus the first point in each of the N/k specified slot cycles must have degree k over F2, and previously used cycles remove k choices. Descent representatives are equivalent precisely under PGL2(F2), of order 6, acting freely because three labeled points determine a projectivity. This proves B_k. For identity or a reflection, the permutation order is coprime to the odd field degree, so the fixed tuple descends all the way to F2 and cannot have N>=5 distinct points.

In a pure descent representative any geometric stabilizing rotation is implemented by a projectivity commuting with Frobenius on the tuple: compare their two orders on three points. Its projectivity is therefore in PGL2(F2). The rotations inject into that group, so the rotational stabilizer has order 1 or 3. A stabilizing reflection, conjugated by Frobenius transport, would produce another reflection differing by g². Then g² would stabilize the tuple; odd N implies g does too, forcing an F2 tuple. Thus there are no geometric stabilizing reflections.

For order-three symmetry, fix the literal slot rotation by N/3. Its projectivity M is in the unique order-three conjugacy class of PGL2(F2) and has centralizer of size three. It has no fixed points over any odd extension of F2 (its two fixed points are in F4 minus F2).

If 3 does not divide k, M and Frobenius act independently on degree-k points. No mixed operation M^j sigma^i with j not divisible by three can fix such a point: take its k-th power to get a nonidentity power of M. There are N/(3k) specified joint slot orbits and each previously used joint orbit removes 3k choices. Divide by the centralizer to get C_k.

If 3 divides k, the slot rotation by N/3 is one of the two order-three powers of g. Its pointwise equation becomes sigma^(k/3)x=M^v x for a fixed v=1 or 2. In the degree-d subfield there are no solutions when d|k/3. Otherwise the Frobenius in the equation has order three there. Descent gives exactly 2^(d/3)+1 points (a projective line over the fixed field). Möbius inversion on d|k now gives E_k exact-degree-k points. They fill the specified g cycles just as above, this time removing k per choice. Quotienting by the centralizer gives C_k.

Finally, twisted Burnside computes the number of geometric dihedral orbits fixed by sigma from the sum of the fixed tuple counts over all twists divided by 2N. It applies unchanged to the invariant subset with order-three stabilizer, which explains the same denominator in the nonfree formula rather than division by a free orbit size.
