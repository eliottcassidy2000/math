# Exact prime-ending distance from the first nonzero Gilbreath driver

This note extends the [coarse parity renewal certificate](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) and the [linked wheel completion test](https://github.com/eliottcassidy2000/math/blob/d59302f59254594b599a08b963a5b382bd767da4/research/hadamard-gilbreath-linked-wheel-universal-leading-apex.md). It is a necessary condition on parity patterns, not a bound on prime gaps or a proof of renewal.

Let two adjacent blocks have L=2^k half-gaps each, and write their raw parity XOR as f(X), using positions 0 through L-1 as coefficients over F_2. The right-diagonal Pascal read of the whole word at depths L through 2L-1 is exactly the coefficient sequence of f(1+Y): in Pascal row L+j the high digit chooses either raw block and the low digits select subsets of j. With the chronological convention for those raw blocks the band is instead the coefficient sequence of X^(L-1)f(1/X) evaluated at X=1+Y. Reversal does not change the first nonzero index m, since it preserves the multiplicity of the root X=1. Thus m is unambiguous.

**Two sharp bounds.** If the first nonzero driver is at index m, the raw half-gap parity words differ at no fewer than 2^popcount(m) sites. If m>=1, write the odd-prime ending bit as (p-1)/2 mod 2. The two endpoint words, each of length L+1, differ at no fewer than 2^popcount(m-1) sites even after allowing a global interchange of endings 1 and 3 in one block. Both lower bounds can be tight together in the parity model.

**Proof of the raw bound.** Split f=f0+X^H f1 with H=L/2 and deg(f_i)<H. Then
```
f(1+Y) = (f0+f1)(1+Y) + Y^H f1(1+Y).
```
If m<H apply induction to f0+f1, whose weight is at most the weight of f. If m>=H, f0=f1 and the weight doubles while the induction index loses its highest binary 1. The base L=1 is immediate. Equality holds for f=(1+X)^m by the binary binomial identity.

**Endpoint lift.** For m>=1 set Q=f/(1+X), of degree at most L-2. Its coefficients are the cumulative XOR of the two half-gap words. The endpoint mismatch word, after agreeing at its first position, consists of one zero followed by the L coefficients of Q (including its final zero). Apply the raw bound to Q at index m-1. Complementing all mismatches adds the all-ones polynomial 1+X+...+X^(L-1)=(1+X)^(L-1) to Q, and flips the additional zero. This preserves index m-1 and cannot evade the lower bound. The equality example above has Q=(1+X)^(m-1) and satisfies the shared-middle-endpoint condition after anchoring the first ending. Any such parity pattern is realizable by positive odd-integer tapes, without demanding primes.

**Using both tests.** Given upper bounds A on raw parity mismatches and B on normalized endpoint mismatches, a first nonzero index m>=1 requires popcount(m)<=floor(log2 A) AND popcount(m-1)<=floor(log2 B). For instance, with at most two raw mismatches and one endpoint mismatch, only m=1 survives; with two of each only m=1 or 2 survive. This explains why a late index is not uniformly expensive: at a power of two the raw lower bound is only two, but the integrated endpoint bound is the index itself. Near the next power of two the raw bound does the work. At L=256, m=128 costs at least 2 gap bits and 128 endpoint labels; m=255 costs at least 256 gap bits and 128 endpoint labels.

A zero band is the special equality case f=0. Then the ending words coincide or are complementary as entire named words, not merely in counts. For consecutive blocks the choice is made by the parity of the total half-gap across the first block.

## Exact finite replay

Enumerate all nonzero binary words for L=2,4,8,16 (65,808 total). Compute f(1+Y) by XORing coefficient i+s into i for each one-bit stride s when i&s=0. Tabulate minimum Hamming weight at each first nonzero index; for m>=1 also tabulate min(b,L+1-b), where b is the count of ones in the cumulative XOR. Every minimum agrees with the formulas, and the joint equality word is given explicitly above.
