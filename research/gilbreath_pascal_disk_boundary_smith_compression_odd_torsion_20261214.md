# Later Pascal disk contacts create odd torsion

The [Pythagorean first contact](https://github.com/eliottcassidy2000/math/blob/a600ffea492e25e0bc769e6fff5624d0151ad8e8/research/pascal_pythagorean_contact_sierpinski_shell_tournament_smith_gilbreath_20261214.md) can create one factor 2, and the [next star band](https://github.com/eliottcassidy2000/math/blob/44d149122f528aec77f0183f4eaca3134b8bf80c/research/heraclitus_gilbreath_post_contact_pascal_star_smith_recovery_20261214.md) restores unimodularity. Beyond the star, the binary support does **not** restrict the Smith factors to powers of two. A whole thin shell can be priced by a small exact boundary presentation, without touching the bulk square in Smith reduction.

## Locate the large endpoint of every deleted pair

Use the no-carry staircase of side M=2^s. On the principal square 0≤x,y<R, write B_xy=1_(x&y=0). The open disk deletes those entries for which x²+y²≥R². Put S=M−1 and suppose R>S/√2. No deleted pair can have both coordinates ≤S/2: its squared norm would be at most S²/2. Nor can both coordinates exceed S/2, since x&y=0 implies x+y≤S. Thus each deleted pair has a unique large endpoint x>S/2.

Let x_*=(S+sqrt(2R²−S²))/2. For a large endpoint x, the greatest possible squared norm consistent with the staircase is x²+(S−x)², attained at the bitwise complement (and S−x<R). Hence the deleted pairs' centers lie in [ceil(x_*),R−1]. The number c of actual centers is at most R−ceil(x_*). With h=M−R and h≤M/4, this is O(h²/M), because

    R−x_* = (h−1)² / [2(R+x_*−S)].

That explains why an O(sqrt(M))-thick circular band can have a constant-size boundary presentation even when the square and its Young staircase are large.

## Exact Smith reduction

Let E be the R×c matrix of unit columns at the centers, and F the R×c matrix whose jth column marks the deleted neighbors of center j. The disk matrix is B−EFᵀ−FEᵀ. Put U=(E,F) and V=(F,E). The old no-carry factorization gives B=ZDZᵀ unimodular, so K=B⁻¹ is integral. Define the 2c-square boundary matrix

    C = I_(2c)−VᵀKU
      = [ I−FᵀKE    −FᵀKF
          −EᵀKE      I−EᵀKF ].

The integer cokernel of the disk matrix is **exactly** that of C, including zero Smith factors. Use the same integral block matrix [B,U; Vᵀ,I]. Eliminating against the lower identity gives (B−UVᵀ)⊕I; eliminating against the unimodular B gives B⊕C. Both use only unimodular row and column operations. The determinant ratio is det(C). This also recovers the one-center formula of the star result, but makes no cancellation assumption between different stars.

There is a simple exact way to read K without inverting an R-square matrix. For 0≤z<M put

    g(z)=Σ_(z⊆t<R) (−1)^popcount(t),   
    K(i,j)=(−1)^popcount(i)+popcount(j) g(i|j),

where the exponent in the second line is the sum of the two popcounts. The first sum is an ordinary superset zeta transform of the signed prefix; it can be evaluated in O(M log M). Moreover g(z) lies in {−1,0,1}: compress the free bits of the supersets of z, in their numerical order, and the retained prefix is a prefix of alternating Thue–Morse signs, whose adjacent pairs cancel. The inverse entries individually stay in {−1,0,1}, but contracting them against different neighbor columns can introduce new odd torsion.

## Actual examples, with a separate observed sign bit

For M=256 and R=199 the centers are exactly 188,…,198, so a 22-square boundary matrix describes the 199-square disk. Its determinant is 10. Independent full-square Bareiss elimination gives det(B)=−1 and det(disk)=−10; direct rank is 198 both modulo 2 and modulo 5, and 199 modulo 3. The disk therefore has one nonunit Smith factor, **10**. For M=512,R=409 the ratio is 6 (one nonunit factor 6), and at radius 405 it is 576 with mod-3 nullity 2. These are integer matrix facts about circular masks of a binary staircase, not a prime-wheel filter.

There is another distinction even at fixed determinant. With M=128, h=M−R=28 or 29, the ratio is 4 in both cases. At h=28 mod-2 nullity is 2, so the factors are 2,2; at h=29 nullity is 1, so the only factor is 4. The corresponding discarded sign XORs on the **actual consecutive-prime** mod-4 wall chart are 0 and 1. For M=256,R=199 the deletion loses 142 entries, 66 whose sign is active, with XOR 1. For M=512,R=409 it loses 250 entries, 134 active, with XOR 1. Thus determinant, Smith spectrum, and the situated prime observer are separate invariants.

For the sign read use the first M+1 primes including 2, so the full-gap row has M entries, and construct row t by ordinary adjacent absolute differences. A removed cell (x,y) reads comparison sign at time x−1 and column y; it is active when the row-x output is 2 mod 4. Both orientations of each deleted pair are read separately.

Replay: enumerate each high center x with S/2<x<R and each y with ceil(sqrt(R²−x²))≤y≤S−x and y<R; keep only x&y=0. For numerical reliability one may replace the square root by the exact squared inequality. Form E,F and K, compute det(C) by fraction-free elimination, and compare to full-square elimination on the above small cases. Across 706 tested circular cuts at sides 16 to 2048 (excluding cases with more than 24 centers), five ratios had an odd prime factor: 10 at (256,199), 6 at (512,409), 576 at (512,405), 6144 at (2048,1807), and 576 at (2048,1806). This is not a global classification of odd factors, and none of these observers bounds the actual wall.
