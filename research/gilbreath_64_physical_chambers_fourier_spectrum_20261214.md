# Exact harmonic spectrum of the 64 physical Gilbreath chambers

**Result.** The physical depth-three chamber graph has adjacency second eigenvalue **1+sqrt(2+sqrt(2))**, simple. Its combinatorial Laplacian gap is **2−sqrt(2+sqrt(2)) ≃ 0.152240935**. The slow mode is odd under reversing the *middle raw increment* and even under the other two raw sign reversals. The 64 tournament addresses do not determine this spectrum: their full one-arc edit graph has Laplacian gap 2. The physical graph is a finite chart geometry, not a stochastic law for prime windows.

Use the [64-chamber physical fan](https://github.com/eliottcassidy2000/math/blob/56b1457156cce7de873a39a857b4143e68b21bec/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md). In an orthant its eight sectors are an 8-cycle in their planar angular order around A=B=C, for A,B,C the three absolute raw increments. Each sector has one boundary seam. Their labels around the cycle, up to rotation and reversal, are
```
        A A A B B C C C.
```
This follows from the 3,2,3 boundary subdivisions on A=0,B=0,C=0. Across a seam the same absolute boundary segment occurs in both orthants; reflection flips just the corresponding raw sign with no angular relabeling. Thus write a vertex as (s,j) in F₂³ × Z/8, j the angular position. Its neighbors are (s,j±1) and (s+e_label(j),j). For example, every coordinate ray of the original octahedron has eight incident triangles (two per adjacent orthant), each subdivision ray on an octahedron edge has four, and each orthant center has eight. The planar dual therefore has **20 square faces and 14 octagonal faces**, with no hexagonal faces in this embedding.

## Full block diagonalization

For a sign character indexed by (a,b,c)∈{±1}³, the adjacency acts on the j-coordinate by the eight-cycle adjacency plus the diagonal (a,a,a,b,b,c,c,c). This is an exact Fourier decomposition into eight 8×8 self-adjoint blocks. Rotation/reflection interchanges a and c, and multiplying a vector at angular position j by (−1)^j conjugates the negative of a block to the block with all three signs reversed. Hence only three characteristic polynomials are needed to specify the entire spectrum:
```
 (+++)   (t−3)(t+1)(t−1)^2((t−1)^2−2)^2
 (−++)   t^8−2t^7−10t^6+18t^5+24t^4−34t^3−14t²+10t−1
 (+−+)   t^8−4t^7−4t^6+28t^5−10t^4−36t^3+12t²+12t−3.
```
The first comes from the cycle eigenvalues; the other two can be reproduced by the cyclic determinant or by exact traces and Newton's identities. The attached formula for the top nontrivial eigenvalue does not rely on a numerical spectral computation.

## Which block is slowest?

For any nontrivial character, replace all but one negative potential by +1. Monotonicity of the largest eigenvalue under diagonal increase follows from the variational principle. A single A- or C-negative block has three adjacent negative sites. By rotating the cycle and keeping only an adjacent pair of those sites, it is strictly dominated by the B-negative block. Strictness follows from positivity of the top eigenvector (shift both matrices by 2I to use Perron–Frobenius on a connected nonnegative matrix). The next eigenvalue within the (+++) block is 1+sqrt(2); the B-negative block exceeds it, e.g. by the test supported on the path of six positive sites, whose top eigenvalue is 1+2cos(π/7). Thus the top eigenvalue of the single B-negative block is the global second eigenvalue.

Rotate so the two B sites are adjacent at positions 0,1. The top eigenvector is invariant under reflection across the midpoint of this pair (simplicity and positivity). Pair the sites from that end of the cycle. The restriction is an ordinary symmetric tridiagonal 4×4 matrix with diagonal (0,1,1,2) and all three off-diagonals equal to 1: at either end, the reflection pair has an internal edge, adding one to its diagonal. Its polynomial is
```
   t⁴−4t³+2t²+4t−1=(t−1)^4−4(t−1)^2+2.
```
The largest root is 1+sqrt(2+sqrt(2)). The simple Laplacian eigenvalue is then 3−t. For the lazy simple random walk the gap is (3−t)/6; the non-lazy walk is periodic because every move flips the parity of j+s_A+s_B+s_C.

The physical sign-word address records a tournament, but the Laplacian separates the three raw increments asymmetrically. The distinction comes from a missing edit geometry: B has only two seam segments, while A and C have three. This makes the theorem a concrete graph-harmonic dictionary for a fold fan, not an absolute shtuka or a Gilbreath height estimate.