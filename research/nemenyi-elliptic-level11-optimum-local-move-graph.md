# The local-move graph of the full-translation elliptic tournament optima

The [full-translation, equal-price distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) gives the histogram of distances between labeled optima. Its factorization also determines how local moves navigate the optima. Work with the same 155-point finite model, **without** identifying global reversal, and measure arc distance in units of 155. Join two distinct optima if their distance is at most three units. The resulting graph is exactly

    K₄ □ Q₅ □ I₂₀,

where Q₅ is the binary five-cube and I₂₀ is the graph on the sixty cyclic intervals of lengths 9, 10 and 11 in a twenty-cycle, with edges when one interval is obtained by adding or removing one endpoint. In particular the graph is connected and three is its sharp connectivity threshold. All statements concern combinatorial reorientation of a fixed, small, marked board, not any recovery of curve scalars or global rank.

## Product graph and exact gap

The factor description before taking pair distances gives two unrestricted bits of weight one, five unrestricted bits of weight three, and one of the sixty intervals with distance equal to three times size of symmetric difference. Within the two unit bits any distinct word is reachable (cost ≤2). A weight-three move can alter just one weight-three bit or one interval endpoint; it cannot be combined with any other alteration. This is exactly the displayed Cartesian adjacency. At distance below three the heavy coordinates are frozen, leaving disconnected groups of four. At distance three the interval factor is connected: changing the start of a length-ten interval by one can be done by first removing then restoring an endpoint, and every other interval meets the length-ten layer.

The unnormalized graph Laplacian has spectral gap

    3 − sqrt(1+8 cos²(π/20)).

To see it, take Fourier frequency j=0,…,19 in the starting index of I₂₀. The degree diagonal is (2,4,2), and each neighboring-length off-diagonal has complex magnitude 2|cos(πj/20)|, since the start is unchanged or shifts by one. Gauge away the two phases (the length index is a path). The three eigenvalues per frequency are

    2,   3−sqrt(1+8 cos²(πj/20)),   3+sqrt(1+8 cos²(πj/20)).

The zero is at j=0; the next minimum is at j=1 or j=19. The other Cartesian factors have gaps 4 and 2, so neither lowers it. This is a Laplacian property of the *optimal orientations*, not the adjacency spectrum of any one tournament. The distance histogram alone would not imply this decomposition; the independently marked free bits and the interval endpoints are what specify the actual moves.
