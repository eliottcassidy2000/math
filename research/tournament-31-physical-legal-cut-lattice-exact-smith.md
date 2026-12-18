# The full signed physical Steiner lattice has five independent tests

The [index-279 circulant](./tournament-31-named-residual-circulant-two-prime-seam.md) accounts for distance totals. Now retain the starts of all physical pairs and take the **465×465 integer incidence matrix B** of the 465 legal triangles in the named 930-triangle reserve. Its cokernel is exactly

    (Z/2)^30 × Z/9 × Z/961 × Z/30319 × Z/1127075101516813.

These quotients are realized by explicit tests: the mod-two vertex-boundary vector (even total) and four modular translation charges verified in the [determinant replay](tournament-31-physical-legal-cut-lattice-exact-smith-replay.js). Equivalently a physical edge-demand vector can be filled by **signed** integer legal triangle weights if and only if all five tests vanish. This statement does not impose nonnegative weights or upper caps on individual triangles and does not solve physical Steiner placement.

## The extra 31-adic digit is position-sensitive

Use pair coordinates (d,s) with undirected distance 1≤d≤15 and short-arc start s. The mod-9 read is the old distance charge, h_d=7^i for d=±3^i, with translation root 1. The two larger odd reads are the [physical charges used against eight progressions](./tournament-31-no-eight-progression-placement.md). In between, there is a third, distinct physical read modulo **961** with root **652=1+31·21** and distance coefficients

    531,543,924,343,764,410,484,938,71,948,320,524,842,820,1.

Multiplying each coefficient by 652^s adds a first-moment term of order 31 on the actual pair start s. Reducing mod 31 loses that term and leaves the earlier aggregate square charge up to a unit. The particular lift 652 comes from the simple zero of the legal position determinant at t=1 mod 31; the replay only needs the stronger, easily checkable statement that this root and the displayed coefficients annihilate every named legal triangle mod 961. Thus the 31² factor is one glued register, not two unrelated mod-31 obstructions.

## Exact index and sufficiency

Think of B as a 15-by-15 matrix of circulant blocks of size 31. A legal triangle starter T has at most one edge of each distance, so its block coefficient is t^s or 0. Over each CRT field with prime p≡1 mod 31, Fourier decomposition gives det B as the product of the fifteen-dimensional determinants evaluated at the 31 roots. Compute these residues, and reconstruct the unique signed integer under the Hadamard bound |det B|≤3^(465/2): each physical column has three ones. The replay uses 17 explicitly checked primes, whose product exceeds twice that bound, and yields

    |det B| = 317346341418822570108476322742272
            = 2^30 · 9 · 961 · 30319 · 1127075101516813.

The mod-two vertex-boundary map is onto its 30-dimensional even-total subspace, because an edge gives the sum of its two endpoint basis vectors. Every legal triangle maps to zero there. Each odd-charge map vanishes on legal triangles and surjects onto its cyclic factor (a suitable edge coefficient is a unit). The four odd orders are pairwise coprime, and are coprime to two, so the joint map is surjective by CRT on the source lattice. Their target's product order equals |det B|, forcing its kernel to be exactly the legal column lattice. This proves completeness of the tests without having to estimate ranks at each prime separately.

The exact index explains how mod-2 cycles, the tripartite clock, and three location-sensitive translation reads can all coexist in one comparison object. It also gives a full signed filter for any proposed set of progression triangles: subtract their edge incidences from the all-ones demand and test it. Passing the filter is strictly weaker than finding the required binary set of legal triangles.
