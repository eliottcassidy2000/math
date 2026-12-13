# One universal scalene placement, with no input size bound

Combine the [bounded rational inverse](https://github.com/eliottcassidy2000/math/commit/6a261fcb5adab5d9075e0890ce0dd200d6f64716) with the [finite rational-bank ghosts](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e). A fixed **algebraic** triangle, independent of the mask size, removes the need for a prior bound. This uses Baker's established linear-independence theorem for logarithms, not Schanuel.

Choose d_1=sqrt(2)/10, d_2=sqrt(3)/10 and three wire lengths (1-d_1,1-d_2,d_1+d_2), so half-perimeter is one. Write c=d_1+d_2 in (0,1). The full spectral precision curve determines a finite probability law with atoms

    X_i = log_2 S + d_1 log_2(j/u_i) + d_2 log_2(j/v_i),

where S is total retained area, j the inner width and (u_i,v_i) the ordered block widths, as in the bounded inverse.

## Why this placement is universal

Two distinct triples of positive rationals (S,r,t) cannot give the same X. Subtract their reads and expand the three rationals in prime powers. Each coefficient of ln(ell) is an algebraic number of form a+d_1 b+d_2 c', with a,b,c' integers. The real logarithms of distinct primes are Q-linearly independent by unique factorization; they are also independent after adjoining 2*pi*i by imaginary parts. [Baker's theorem](https://www.cambridge.org/core/journals/mathematika/article/linear-forms-in-the-logarithms-of-algebraic-numbers-ii/123780AC339E1DAD5460D936F2C863CE) makes them independent over the algebraic numbers. Hence every coefficient vanishes. Since 1,sqrt(2),sqrt(3) are Q-linearly independent, all three prime-exponent vectors agree. This recovers S and the two marked ratios uniquely from each atom.

## Why the inverse can start without a promised bound

Each u_i,v_i<=S, so from any one atom,

    X_i >= (1-c) log_2 S + c log_2 j.

Both summands are nonnegative. Any coarse upper bound U on X_i immediately gives S<=2^(U/(1-c)) and j<=2^(U/c); the block widths are bounded by S. Thus one can enumerate a finite candidate list for each atom even if no bound came with the curve. Distinct candidates are proved unequal above, so successive certified approximations eventually separate that finite list. This is a statement about exact atom data with access to arbitrary precision, not uniform numerical conditioning or recovering an unknown number of atoms from a fixed number of noisy samples.

If P_i denotes the atom mass, then P_i S (j/u_i)(j/v_i)=n_i j^2. The remaining scale ambiguity is exactly the one in the bounded inverse: set j_0 to the least common multiple of the reduced numerators of the ratios and then scale all widths and the inner width by d while dividing multiplicities by d^2, whenever integral. One norm reading resolves it. These scalings preserve atom locations and masses for every triangle; there is no placement that disambiguates them from these curves alone.

As a bounded-inverse alternative without Baker, one fixed rational curve obtains the same data-derived upper bound, and a second rational placement chosen after that bound can use the earlier mixed-radix inverse. The distinction is between one universal exact placement and an adaptive pair of rational placements.
