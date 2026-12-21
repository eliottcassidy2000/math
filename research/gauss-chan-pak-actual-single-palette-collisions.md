# Exact palette collisions on actual strong tournaments

The [strong cover-polynomial difference lattice](https://github.com/eliottcassidy2000/math/commit/4e8a1a2b31152ebd19badd0de656e99755515906) bounds linear recovery. An exact equal-register pair is stronger: it defeats *any* decoder that knows the order and sees just that cover count, including nonlinear decoders. Here are examples with two and three slots. In particular the sharp universal mod-three and mod-sixteen constraints can be made sharp within actual equal-count fibres (combine mod three with the public odd parity in the two-slot case).

Use vertices 0,...,n−1. All arcs are forward except j→0 when bit j of the word is 1, for 1≤j≤n−1. These tournaments are strong exactly when the first bit is 0 and last bit is 1: then 0 reaches vertex 1 and hence every other vertex, and all vertices can reach the last one which returns to 0. Failure at either endpoint gives a source or sink.

| slots k | order n | word A | word B | shared F(k) | H(A), H(B) |
|---:|---:|:---|:---|---:|:---|
| 2 | 9 | 00010001 | 01010101 | 5268 | 129, 117 |
| 2 | 12 | 00001101001 | 00110001101 | 160624 | 1141, 1147 |
| 3 | 17 | 0010011000110001 | 0010011011010001 | 4152199839 | 30581, 30277 |
| 3 | 17 | 0001101000101001 | 0011101110110101 | 4493495337 | 34099, 34131 |

At order 12, public oddness and the universal mod-three relation determine H modulo 6 from two slots. The gap of 6 in the table means no larger modulus in divisibility order can be guaranteed, even for an arbitrary nonlinear decoder with the full integer F(2). At order 17 the two three-slot collisions have Hamilton gaps 304 and 32, whose gcd is 16. So no modulus outside the divisors of 16 can be guaranteed from exact F(3) by any decoder at that order, and the universal relation attains modulus 16.

## Fast exact family search

All nontrivial cycles contain 0. Write C_d for the number of pairs of word positions i<j with labels 0,1 and j−i=d. A directed odd cycle starting 0→i→⋯→j→0 chooses an **even** number r of the d−1 strictly intermediate positions; its length is r+3. The [odd-cycle expansion](https://arxiv.org/abs/2307.05569) therefore gives

    F(k)=k^n + Σ_{d≥1} C_d k^(n−d−1)[(k+1)^(d−1)+(k−1)^(d−1)].

At k=1 use 0^0=1, giving H. Every label word may be built forward; appending a 1 adds one pair for each preceding 0, with known distance. This computes both scores by exact integer additions. Partition all allowed words by F(k) and test if H varies in a bucket. Within this family there is no unequal-H collision through order 8 for k=2 or through order 16 for k=3. The first k=2 collision that changes H mod 4 occurs at order 12. These are family minima, not minima over all strong hosts. Independently, direct Hamilton-path subset DP followed by ordered-slot convolution verified the 9-vertex and first 17-vertex rows without using odd cycles.

This moves from the lattice to actual tournament fibres, unlike [joint palette sharpness on a formal difference vector](https://github.com/eliottcassidy2000/math/commit/7ac1ad6dc5c076e382905dcf4b5c8fa76438dc30). It also contrasts [a promised family where one exact count decodes the whole histogram](https://github.com/eliottcassidy2000/math/commit/1a72a378d10d117ad4b32ad2782adbf3f46d408c) and a [multiple-probe strong readout](https://github.com/eliottcassidy2000/math/commit/78d620b965de7bfba38dc57fbd5a2fe5d2c8421b). The limitation is on one particular palette report, not on all possible tournament interfaces or on odd-count coverage.
