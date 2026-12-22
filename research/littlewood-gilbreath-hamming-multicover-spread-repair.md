# Fourfold redundancy repairs the Hamming phase-volume obstruction at rank four

Use the [Hamming star-bank volume bound and Fourier rigidity](https://github.com/eliottcassidy2000/math/blob/0cef5a90d4f6c94977e624ed245f587af519a083/research/littlewood-gilbreath-hamming-star-bank-fourth-rank-obstruction.md) and the protected phase notion from the preceding [parity bank](https://github.com/eliottcassidy2000/math/blob/edbc5240f7cde45b9a6f211b78388402f130232f/research/littlewood-gilbreath-residue-star-parity-complete-erasure-spectrum.md).

Let lambda be the required number of distinct eligible phases per tape; this survives lambda-1 phase erasures. For Hamming reference code C in length 2^r-1, the lower bound is lambda |C| + lambda(1-2^-r)2^(2^(r-1)) total tuples.

**Results.**
- For every r>=4 the volume bound is unattainable for any odd lambda, and also for lambda=2.
- If r is even the volume bound is attained at lambda=2^(r-2), using a spread of two-dimensional binary subspaces (F4 lines).
- If 3 divides r it is attained at lambda=2^(r-3), using a spread of three-dimensional subspaces (F8 lines).
- In rank four the *first* demand achieving the volume bound is exactly lambda=4: the total bank is 4*(2048+240)=9152. This is a 3-erasure bank. It exploits the five F4 lines, not a conjectural high-rank self-converse tournament census.

## Equality equations with multiplicity

Write H_z={i:z dot i=1}, z != 0, and B_z(x)=sum_(i in H_z) x_i i. At equality all leaf-only tuples have maximal subcube size and every noncode tape gets exactly lambda hits. The previous Fourier argument applies to the nonnegative integer multiplicity function g_z of selected odd patterns on H_z: it forces g_z(x)=h_z(B_z(x)), where h_z is a nonnegative integer function supported on z dot b=1 and sum_b h_z(b)=lambda. In particular all Fourier support is within restrictions of linear characters. The pair intersections H_z cap H_y are contained in exactly two of the H_t, so the coefficients must cancel. Define

    c_z(y)=sum_(b:y dot b=1) h_z(b).
    A_z(y)=lambda-2c_z(y).

For distinct nonzero z,y, the exact condition is A_z(y)+A_y(z)=0, i.e. c_z(y)+c_y(z)=lambda. Conversely together with support and mass these conditions cancel every proper nonconstant Walsh coefficient; the constant and H_z coefficients then give exactly lambda(1-1_C). Thus the multiplicity equations are necessary and sufficient at the subcube level.

## Odd lambda and lambda two

Let v_z=sum_b h_z(b) b mod2. The intersection equations imply y dot v_z+z dot v_y=lambda mod2, and z dot v_z=lambda mod2. For odd lambda the alternating Gram matrix of all 2^r-1 labels again has rank 2^r-2<=2r, impossible for r>=4, independent of the size of lambda.

For lambda=2 write the two (possibly repeated) b values as b_z and b_z+v_z. Now y dot v_z=z dot v_y and z dot v_z=0, so the map z->v_z is linear with alternating bilinear form: test linearity against the coordinate basis, using symmetry, including z=y. Choose two disjoint two-dimensional subspaces U,W orthogonal for this alternating form. They exist in every dimension >=4 by the standard binary symplectic-plus-radical basis (take two symplectic pairs, a pair and two radical directions, or four radical directions as available).

For each nonzero z in U and nonzero y in W, both dot products with the difference vectors vanish. Hence c_z(y)=2(y dot b_z) and c_y(z)=2(z dot b_y), forcing

    y dot b_z + z dot b_y=1 in F2.

There are nine equations. Summing them gives zero on the left because the three nonzero vectors of either plane sum to zero. The right is one. Contradiction. This is a nine-edge parity certificate, not numerical infeasibility.

## Spread construction

Partition V minus zero into the nonzero points of subspaces K of dimension s=2 or s=3 using the lines over F_(2^s) if s divides r. In each K use the earlier rank-s volume-perfect assignment: for z nonzero in K choose a functional beta_z on K with beta_z(z)=1, beta_z(y)+beta_y(z)=1 for distinct nonzero z,y in K. The exact masks in a chosen coordinate basis are (1,3,2) for s=2 and (1,7,2,5,6,3,4) for s=3.

Set h_z(b)=1 if the linear functional y->y dot b restricts to beta_z on K, otherwise zero. There are 2^(r-s) such b, each z dot b=1. Its unnormalized Fourier transform vanishes outside K since it is an affine fiber of K's orthogonal complement. For z and y in different spread blocks both cross transforms vanish; within a block their opposite signs cancel by the finite assignment. Hence equality holds with lambda=2^(r-s).

This produces exactly one copy of each selected subcube (h_z is Boolean, so is g_z). Each subcube can compile to a distinct phase tuple: at equality its chosen tuple must fix the full H_z, because a smaller fixed set cannot avoid C by the minimum dual support argument; thus distinct subcube patterns cannot compile to the same tuple. The reference-word center obligations can also be filled with lambda distinct choices: each other reference differs in at least three coordinates, hence the tuple inventory for a reference is at least 3^(|C|-1) (for rank >=2). The CRT realization is as before.

Rank four has exactly five two-dimensional F4 lines partitioning 15 nonzero labels. The lambda=4 construction, odd-demand obstruction, and lambda=2 certificate prove the claimed first perfect-multiplicity threshold.

## Three archive transfers

- [November first-25 Petersen five-spread reset](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/first25_spread_target_returns_20261116/README.md): its literal F4² partition of 15 labels into five triples is exactly the spread used at rank four, now in the Hamming dual-label space.
- [S97 Richelot/Frobenius and thirty Fano carriers](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/supersingular/RICHELOT_FROBENIUS_AND_FANO.md): three-dimensional marked planes and extended-Hamming kernels distinguish code incidence from equal size; the F8 spread gives separate seven-label local orientation blocks, not a rational isogeny assertion.
- [July THM-650 mod-two crossing pair space](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-650-pairspace-rank-and-quotient-min-20.md): exact odd parity constraints across a physical pair bank can be combined into a short obstruction; here two orthogonal planes give a nine-equation contradiction at demand two.

No claim about actual prime adjacency or every other robust demand.
