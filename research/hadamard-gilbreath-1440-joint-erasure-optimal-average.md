# Exact joint prefix storage for 1440-phase erasure windows

Start with the [single-window graph](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md), its [triangle/matching partition](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) and the [product clique bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797899724355899).

The isolated label of each four-word fiber, with bits (1,5)=(1,0), has no edges to the other type globally. Masks 1,4,8,16,64 preserve type; mask 2 needs bit 5 set; the 32 edges each of masks 32 and 34 are already used by the 32 explicit triangles. Thus the graph splits into a 96-vertex three-colorable part partitioned into triangles and a 32-vertex bipartite part partitioned into edges. Use the archived trit in the first part and parity of the other five bits in the second.

For m independent windows, one announced erasure per window, and protected joint storage, confusability is the strong product. Different type patterns have no cross edges. A pattern of t triangle coordinates uses R_t=3^t 2^(m-t) product colors, each occurring once per product clique. Reuse labels 1 through R_t for each pattern. The resulting nested color-class sizes are

    s_j = sum_{t : j <= R_t} binom(m,t) 32^t 16^(m-t).

Any k color classes take at most min(k, clique size) words in each product clique. The nested coloring attains the resulting bound for every k simultaneously. Therefore its size vector majorizes every coloring, and Huffman coding it gives exact minimum expected binary prefix storage. For m=2 the class sizes are four 2304s, two 2048s, and three 1024s, out of 16384. Combining the smallest weights gives **25/8 bits**, versus 13/4 for concatenating the optimal single-window codes.

Under uniform words, the number T of triangle coordinates is binomial(m,3/4). The nested label J is uniform on 1..R_T conditional on T, so H(J|T)=m(1/4+(3/4)log_2 3). H(J) exceeds that by at most log_2(m+1), and binary Huffman overhead is less than one bit. Thus the exact asymptotic rate is **1/4+(3/4)log_2 3** bits/window. This concerns the finite erasure witness, not prime occurrence or the Gilbreath wall.