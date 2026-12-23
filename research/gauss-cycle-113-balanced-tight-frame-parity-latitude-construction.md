# All dimensions of balanced tight-frame existence via Fourier and complementary latitudes

Cycle 128/223 · 000113 (manifest only; independent geometry). The exact d=5 threshold in 112 sits inside the classical existence classification, and the following construction makes the parity mechanism explicit in the exterior Frobenius dictionary. The classification of spherical 2-design sizes is due to Mimura (1990), as documented in [Munemasa's spherical design overview](https://www.math.is.tohoku.ac.jp/~munemasa/documents/overview.pdf). The proof and application below are given directly.

Let N unit vectors in R^m be balanced with covariance (N/m)I. For positive m,N such frames exist precisely when N≥m+1, except that odd N forbids m=1 and m=N−2. (Repeated labels allowed in the frame formulation.) In particular for m=3 all sizes N≥4 except N=5 exist, not just the Platonic sizes.

## Fourier construction
Work in R^N with the constant row removed. Every paired cosine/sine frequency on the cyclic N-grid gives two orthonormal real rows, pointwise squared row norm 2/N and row sums zero. Select m/2 nonzero non-Nyquist frequency pairs if m is even. The resulting row projection has constant diagonal m/N, so its columns multiplied by √(N/m) give desired vectors. If N is even and m odd, add the alternating normalized row (−1)^j/√N to (m−1)/2 paired frequencies; the same proof works. In either case enough frequencies exist because m≤N−1.

The complement operation is exact: if P is the row projection with P1=0 and constant diagonal m/N, then I−J/N−P is the projection of rank k=N−1−m with constant k/N and still kills 1. A frame in dimension m exists iff one in k exists, when k>0. Rank one is a balanced sign vector of equal magnitudes, impossible for N odd. This gives both prohibited cases. Rank≤N−1 is necessary by balance.

## Two-latitude repair: only odd/odd case remains
Suppose N odd and both m and k=N−1−m are odd and at least three. By complement reduce to dimension r=min(m,k), so N≥2r+1. Split N into n_1=floor(N/2),n_2=ceil(N/2), each at least r. In dimension r−1 (even), the cyclic Fourier method gives tight balanced unit frames of sizes n_1 and n_2. Embed in R^r with distinct constant heights
 h_1=√(n_2/(r n_1)), h_2=−√(n_1/(r n_2)),
and multiply the horizontal coordinates of each group by √(1−h_i²). Heights have weighted sum zero and weighted square sum N/r, and their absolute values are <1. Mixed covariance vanishes by balance within groups. The horizontal covariance is
 [n_1(1−h_1²)+n_2(1−h_2²)]/(r−1) I = N/r I.
All vectors have norm one. This explicitly bridges the parity obstruction whenever the complementary hidden rank has at least three slots. Use the complement projection if the original m was larger. No obstruction beyond the two stated exceptions remains.

## Three-dimensional consequence
For rank-two complex Frobenius projection (Bloch m=3), the exact equal-diagonal degree-two excess floor 2(N−4)/(3N²(N−1)) |β|⁴ from 111 is attained at every N≥6 by the two-latitude construction (two regular polygons); N=4 is the tetrahedron, N=5 exact excess 9|β|⁴/1250 from 112. At N=6 arbitrary relative rotation of the two equilateral triangles gives a continuous tight family, including the octahedron. Thus the six-site repair is not unique. Odd N=7,9,... are equally legitimate tight designs; the special N=5 is forced by the one-dimensional complement parity, not by an absence of possible later odd sizes.

Historical roots: [odd-even tournament noisy Fourier correction](https://github.com/eliottcassidy2000/math/commit/b47c585c408a50e815e1e4f1e8537c955fb855fd), [odd two-mode/even one-mode repair](https://github.com/eliottcassidy2000/math/commit/8474b9150181eaa62b0a1b7d8cbbc87770225b6c), [Moore length-eleven tight frame via opposite-pair reassociation](https://github.com/eliottcassidy2000/math/commit/ec4bc74e154c607c1c30e523731c09993e5d1d03). The construction shows how the parity defect is transported between primal and complementary shores, and why the actual Frobenius variance floor distinguishes 3,4,5,6. It is not a Fermat prime cutoff or Pollock proof. Next target: exact frame potential at every forbidden odd codimension-one size N=m+2, generalizing the triangular bipyramid.
