# One parity mark restores a logarithmic prime-run bound for overlapping noisy bands

The [overlapping Pascal theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/f349fa4eb20cc0753031ca84aac95d791ad04b45/concepts/guarded-computation/gilbreath-overlapping-pascal-hot-runs-prime-logarithmic-cap.md) derives periodicity of the binary band marks, but the marks alone do not fix noisy gaps. The [isolated-pulse result](https://github.com/eliottcassidy2000/math/blob/a94474c84204e807a0088d885ecd8cb0cccab72e/research/littlewood-gilbreath-isolated-gap-pascal-run-cap.md) is a separate isolation-based bound. This argument tolerates overlap and up to four actual half-gap values while preserving exact prime progression. The additional read is the parity of the observed depth-d row.

Fix d≥1, a gap alphabet in two bands [B,B+U] and [B+H,B+H+U], with H>2^d U. In each band the fixed allowed set has at most one value of each parity. Width U=1 is a natural example with up to four allowed values. Let a stretch of r consecutive depth-d outputs be strictly greater than E=2^(d−1)U. Suppose the parities along this stretch have period Q (including constant parity, Q=1). Write Q=2^v q with q odd, and set
```
P = least power of 2 greater than d,
T = q * least power of 2 at least d+2^v.
```
Then the supporting r+d half-gaps repeat **as integers** with period T, restricted to their finite common domain. In the constant-parity case T=P, so there is no period inflation relative to the exact two-value theorem.

## Why the two reads are enough

Let S be the forward shift over F₂, b the input band bit, and c the parity of the input half-gaps. Comparing the integer tape to B+Hb makes the first-fold error at most U and hence the depth-d error at most E, regardless of overlap. The ideal folds are XOR on {0,H}; thus on the marked stretch (1+S)^d b=1. Applying (1+S)^(P−d) gives b_i=b_(i+P) in the whole input support.

By absolute difference modulo 2, the observed parity row is (1+S)^d c. Its Q-periodicity gives (1+S^Q)(1+S)^d c=0. Over F₂ this polynomial divides 1+S^T: the factor 1+S^q has a simple root at 1 and no repeated roots, whereas Q gives multiplicity 2^v at each of its roots. The additional factor (1+S)^d raises only the multiplicity at 1. Equivalently factor 1+S^q=(1+S)F with F(1)=1; 1+S^T=(1+S)^(T/q)F^(T/q). In the finite block, applying the polynomial quotient uses only inputs i through i+T, yielding c_i=c_(i+T) wherever both positions exist. Also T is a multiple of P because its dyadic part is strictly greater than d. Thus band and parity both repeat with T. Their pair determines the exact allowed half-gap by the injectivity assumption.

The injectivity caveat matters. For d=1 alternate a fixed low half-gap 2 and freely chosen high half-gaps 12 or 14, with B=2, H=10, U=2. Every output is hot and even, yet the choice of high half-gap is arbitrary, so no fixed raw period follows.

## Actual consecutive primes

Let all supporting primes lie in [X,2X]. The m=floor((r+d)/T)+1 period boundaries form a prime arithmetic progression with step C at most T times the maximum physical prime gap in that interval. Every prime ℓ≤m must divide C for large X: if not, one of the first ℓ boundary primes is zero modulo ℓ, and the boundaries exceed ℓ (T≥2 and the input primes are odd). Hence θ(m)≤log C. For fixed d,Q, [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=1) and the prime number theorem give
```
r ≤ (21/40 + o(1)) T log X.
```
With a Cramér-scale gap cap this becomes (2+o(1)) T loglog X. This does not establish such a cap.

A sieve through 3,000,000 gives an example genuinely outside the two-value case: the consecutive primes 248473,248477,248483,248509,248533,248537,248543,248569 give half-gaps (2,3,13,12,2,3,13) and second differences (9,9,9,9,9). The bands are [2,3] and [12,13]. All four gap values occur and the parity mark recovers the four-gap period. Independently enumerating the 4^9 length-nine words over {2,3,12,13} at depths 1..4 and Q=1..4 gives 3,672 hot/parity-period cases, 2,752 with nonvacuous T<9, with no violations.

**Open boundary:** The alphabet restriction does real work. A longer hot run may have parity information but two distinct gaps with the same band and parity. Removing these collisions, or finding additional output reads that separate them, is necessary before this method can treat wider bands or reach the anchored wall at 2.
