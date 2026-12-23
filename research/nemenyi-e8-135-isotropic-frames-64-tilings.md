# 135 intrinsic E8 frames, each with a 64-axis tournament register

The [quartic eight-cube](nemenyi-e8-parity-shore-cube-64-63-tiling-dictionary.md) is one distinguished member of a complete 135-frame system. Every nonzero isotropic class modulo 2E8 determines a unique orthogonal frame of eight unoriented norm-four vectors. Its half-frame cube yields exactly 64 primitive norm-eight antipodal axes plus the 64 doubled-root axes.

## Exact frame count and uniqueness

In the established E8 coordinate model, scale vectors by three. Norm four corresponds to Σn_i²+(Σn_i)²=36 with common residue mod3. The same DP as in [the primitive-axis census](nemenyi-e8-primitive-shore-orbits-and-wedge-grading.md), with cutoff36, gives counts 756,702,702 in the three residue classes, total2160.

The quadratic form q(v)=||v||²/2 mod2 on E8/2E8 has 136 zeros including zero and 120 ones. An exact 256-element replay: choose the scaled integer basis 3e_1,3e_2,(-2,-2,1,1,1,1,1,1),3e_4,...,3e_8 and enumerate the 256 binary coefficient vectors; compute q=(Σn_i²+(Σn_i)²)/18 mod2. The basis determinant relative to the integer-exceptional coordinate lattice is 1/3, so it generates E8. Counts 136 and120 result.

Any norm-four vector belongs to a nonzero isotropic residue (it cannot be twice a nonzero lattice vector because the lattice has minimum norm two). If u,v are two norm-four vectors in the same residue, not equal or opposite, then (u±v)/2 are lattice vectors of norms 2±⟨u,v⟩/2. Both are positive and even, forcing ⟨u,v⟩=0. Thus each of the 135 nonzero isotropic classes contains at most sixteen norm-four vectors. Since 135×16=2160, equality holds in every class. The ± pairs give the unique orthogonal frame.

## From the frame to the two 64-axis sets

For a norm-four frame u_1,...,u_8, use orthonormal real coordinates u_i/2. Because u_i≡u_j mod2E8, every (u_i±u_j)/2 belongs to E8 and has norm two. These vectors generate the integer even-sum lattice D8 in these orthonormal coordinates. D8 has determinant four, hence E8 is an index-two overlattice. Its dual has four cosets: D8, odd-sum integer vectors, and two half-integer spinor cosets. The odd-sum coset contains norm-one vectors and cannot lie in E8, which is even. Hence exactly one of the two half-integer cosets completes E8.

Take the 256 norm-eight cube vertices w=Σ ε_i u_i/2 with ε_i=±1. All are lattice points: the all-positive sum belongs to E8 because the u_i share a mod-two class and there are eight of them, and sign changes subtract u_i. The vertices modulo 2E8 alternate between two classes as one sign changes. The half-vector w/2 is the half-integer vector with coordinates ε_i/2, so exactly the sign parity of the selected spinor coset gives an E8 root. Those 128 vertices are doubled roots. The other 128 are primitive, since a nonprimitive norm-eight vector must be twice a root, and lie in the residue c of the frame (one sign change adds c to the doubled-root zero class). Thus each nonzero isotropic class contains at least 128 primitive norm-eight vectors. The prior exact total 17,280=135×128 proves there are no more.

Consequently primitive norm-eight axes partition canonically into 135 banks of 64 antipodal axes, each of which can be indexed by a six-bit tournament tiling register. The corresponding odd parity banks overlap in their doubled-root directions. By Weyl transitivity on the 240 roots, each doubled-root axis belongs to exactly 135·64/120=72 frames. This is an incidence count, not a claim of independence of the overlapping banks.

Three archive roots: [T11 eigenspace-dimension symmetry](https://github.com/eliottcassidy2000/math/commit/8510da5206bc433cacaea7d92cac8b869be59daa), [n=6 24-way decomposition census](https://github.com/eliottcassidy2000/math/commit/3e376f8fb25656b0d7b2dd0aa73e528b50413262), [A7/D8 slab lattice audit](https://github.com/eliottcassidy2000/math/commit/5294b01e23f705cbea193da04f9bb21021aa7c95). The 135=5·27 and 120 echoes connect numerically to the Fermat/Pollock 3→5/27 themes, but the frame count here follows from the even lattice and exact mod-two quadratic form, not from any statement about Fermat primes.
