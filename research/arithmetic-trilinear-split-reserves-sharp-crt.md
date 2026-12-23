# Sharp labelled CRT tensor rank for arbitrary three-slot reserves

This generalizes [the three-prime rank-one obstruction](https://github.com/eliottcassidy2000/math/commit/b420e05eff921061ab55c0b9c6a15eb20d6da57b), as a statement purely about trilinear tensors and named decompositions.

Fix nonnegative integers a,b,c, not all zero, and put R=a+b+c and L=R. Use three named argument spaces each of dimension n>= L max(a,b,c). Work over a product ring of three distinct prime fields, one for each argument. At the x-prime define

    T_x(x,y,z)=sum_(i=1)^a x_i <y_i,z_i>,

where y_i,z_i are the i-th disjoint blocks of length L (x_i is a single coordinate). If a=0 take the zero tensor. At the other primes rotate the roles, using b and c selectors. The primewise tensors glue by coefficient CRT into one marked tensor. With split labels fixed across primes its exact rank is R. Its local partition ranks are respectively a,b,c.

Upper bound: at each prime use the displayed decomposition, padding every other label by zero. Then CRT lifts the three named lists, of sizes a,b,c.

Lower bound: suppose there are r<R global terms. At least one label occurs fewer times than its reserve. Assume there are fewer than a terms of type x|yz. Reduce at the x-prime. In the span of the first a standard x coordinates, choose x killing every x-linear factor of that type, but not zero; dimension guarantees such an x. The target then is a block-diagonal y,z matrix with at least one nonzero scalar multiple of an L×L identity block, hence rank at least L. Each remaining summand has y- or z-split, so after evaluation at this same x it has matrix rank at most one. Their entire rank is <=r<R=L, a contradiction. The same argument at the x-prime alone rules out any local decomposition with fewer than a terms, since a<=L. The cyclic cases are identical with the other named coordinate.

The block size can always be R; e.g. local profile (2,3,5) makes a global bank of exactly 10 labels necessary even though no prime needs more than 5 terms. This is not about unlabelled tensor rank over a product ring, where a term could change its split under idempotents. No integer coefficient-height bound follows from this example.

Archive splices: [the prime-span XOR tariff](https://github.com/eliottcassidy2000/math/commit/07e0f624c04abd0c51c16d971c55a2b7fc5e1c68) separates linear rank from a constrained physical read; [the signed converse prime-power ladder](https://github.com/eliottcassidy2000/math/commit/0a88b8cbbb694f674ee304b70531fad1ec675304) distinguishes a local class from the maps that carry it; [the marked orientation lift](https://github.com/eliottcassidy2000/math/commit/71979cfae8dfb733e40604eb2d29ac9436ccada0) retains one common coordinate frame. These are mathematical comparisons, not a claim about an actual arithmetic cohomology theory.
