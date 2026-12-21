# Exact edit distance on prime endings for a dyadic Gilbreath driver band

[Riemann's ending chord](https://github.com/eliottcassidy2000/math/blob/6c8b82dfb22ece8232a8c462722401af35cd7ee1/research/riemann-gilbreath-dyadic-prime-ending-chord-tensor.md) turns the length-L band into a Newton transform of XORs of named prime endings. [The weighted gap edit decoder](https://github.com/eliottcassidy2000/math/blob/2aa55a8f71d58499f41f019a75d74c0ce55a0b97/research/gilbreath-shifted-dyadic-band-exact-weighted-decode.md) prices flips of gaps. Here the physical coordinates are the **prime endings themselves**. One interior label flip generally changes two gap bits. The shared prime at the seam changes two distinct chord entries and must be priced jointly.

## Any prescribed band; weighted prime coordinates

Let L be a power of two, and give the 2L+1 consecutive prime-ending marks s_0,...,s_(2L) nonnegative costs w_i, with reverse order (newest first). Put c_i=s_i XOR s_(i+L) for i=0,...,L. For a desired driver band, invert the nonconstant Newton coefficients as in Riemann's identity to get a profile q with q_0=0. The admissible chords are exactly q and its complement. For each of those two choices, form mismatch bits d_i between the existing and target chords. The minimum cost for this choice is
```
sum_(1<=i<L) d_i min(w_i,w_(L+i))
 + min( d_0 w_0 + d_L w_(2L),
        w_L + (1-d_0) w_0 + (1-d_L) w_(2L) ).
```
Take the lower of the two phase costs. For each interior pair, its two endpoints occur nowhere else, so each mismatch requires flipping its cheaper endpoint. The remaining pairs are the path 0—L—2L. Condition on whether its middle vertex is flipped; both end choices are then forced. This also constructs a cheapest edit, including arbitrary partially pinned marks by forbidding their flips. In the unit cost case the last term is simply d_0 OR d_L. The formula was compared with all target ending words on 8,336 input/profile pairs for L=1,2,4.

For a zero driver band, q is all zeros. For a one band, q_i=1 for every i>0, since the sum of all nonconstant binomial coefficients at i is odd for positive i. Thus, in chronological (oldest first) order, the one band differs from the same constant chord phase only at the newest endpoint. If u,v are the oldest and newest chord bits and W the number of ones at the L−1 interior sites, the two distances are:
```
zero = min(W + (u OR v), L−1−W + ((1−u) OR (1−v)))
one  = min(W + (u OR (1−v)), L−1−W + ((1−u) OR v)).
```
Equivalently every distance to a band with at most k ones minimizes the same formula over profiles q_i equal to an XOR of at most k chosen monomials binom(i,r) mod 2 with r>=1. Chord flattening rank is not the cost.

## Consecutive primes: independent scan of the million-gap prefix

With Kaczynski's prefix of exactly 1,048,576 half-gaps from 3 through prime 16,290,089, the minima over all length-(2L+1) consecutive windows are:
```
L     endings→zero  endings→one   gap parity→zero
16             0            0              0
32             2            2              3
64            14           13             15
128           38           38             40
256           94           93             92
512          199          199            204
1024         448          447            442
```
In particular the two physical models need not give the same ordering of distances. The first window attaining the 256 zero-band distance 94 starts at 6,799,579 and ends at 6,807,473. The minimum zero-band gap-edit distance 92 is reached at a different window, 847,813 through 854,957. For L=512 the first zero and one minimum witnesses begin at 8,829,397 and 8,829,349. These are distances measured on genuine prime inputs with hypothetical bit edits, not claims that edited inputs are prime.

Replay: sieve primes p[0..1048576] in the stated interval. For each L set z[i]=(((p[i]>>1) XOR (p[i+L]>>1)) AND 1). At the window beginning at i, u=z[i], v=z[i+L], and W is the rolling sum of z[i+1..i+L−1]. The gap-edit distance to the zero band is the rolling sum of z[j] XOR z[j+1] on j=i,...,i+L−1 (a mismatched gap parity pair costs one). Use the displayed two formulas and minimize each column independently.

There is also a direct transfer of [Euler's raw error support rule](https://github.com/eliottcassidy2000/math/blob/fbf27468767796b67ff19d108a56c386a7012f5a/research/euler-gilbreath-million-raw-parity-error-bound.md). A single prime label at reverse offset i alters driver r iff binom(r+1,i) is odd, by adding the two neighboring gap columns and using Pascal's identity. This uses r+1, not r. The newest label (offset zero) complements the whole band. For several prime labels, take the XOR of these shifted Pascal columns, not the sum of their separate influence counts.

Independent integer replay of the same prefix gives top cap 77 and maximum 1 at row 146. On rows 146–511, the count of driver ones for endpoints 512 through 1,048,575 ranges from **138 to 228**, first tight at 87,942 and 104,033 respectively. Thus even a flip of the newest prime label leaves at least 366−228=138 ones and cannot foil the cap-77 parity count. For every other offset i, count the affected rows by A(i)=#{t in [147,512]: i is a binary submask of t}. A single flip leaves at least max(138−A(i), A(i)−228) ones: the first bound subtracts all changed ones, while the second counts newly created ones alone. The bound meets the needed 76 for **425 of the 513 offsets**, including offset zero. This is a sufficient per-location guarantee, not an assertion that any of the other 88 offsets can actually foil the certificate. Cap and binary reset stay trusted, and the faults here are reports of prime endings, not changes to the primes.

Hadamard's [first-nonzero bound](https://github.com/eliottcassidy2000/math/blob/e4480f06794d0915cfaa62b199eed652b25447b3/research/hadamard-gilbreath-dyadic-driver-exact-prime-ending-distance.md) prices a class of chords from one valuation. The formula above prices a given chord's edits to any named target with shared endpoint and costs. [Parmenides's lacunary cones](https://github.com/eliottcassidy2000/abstract-structures/blob/d5145a8774e13fd8608b23e54c7e88b163ebf936/abstract-concepts/gilbreath-lacunary-prime-cones-zero-parity-and-height.md) show why a small edit distance cannot certify that an unrooted cone has cooled.

[Erdős's Shiu obstruction](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md) prevents a uniform positive lower bound on these distances for a fixed band. This finite margin is not a uniform reset, sparsity bound, or Gilbreath proof.
