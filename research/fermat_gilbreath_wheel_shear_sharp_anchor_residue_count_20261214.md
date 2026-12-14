# Wheel shears: how many starting residues survive?

Uniformly adding t to each positive half-gap changes the cumulative offsets from 2s_j to 2(s_j+jt), while every difference row of positive depth is unchanged. The [Brouwer–Schrijver affine blocking argument](https://ir.cwi.nl/pub/9858/9858D.pdf) gives the unmarked obstruction threshold; [Ramanujan independently applies it to this shear](https://github.com/eliottcassidy2000/math/commit/378683c264fdedf80f9e12728329064b0ebc8ff7). The extra question here is **which starting residues are available as the shear varies**, and whether the marked prime 3 is among them.

## Sharp count of viable starts at one wheel prime

Let p be an odd prime, N the number of putative primes, and s_0=0,s_1,…,s_(N−1) the cumulative sums of the positive half-gaps. Call b∈F_p viable if there exists t∈F_p such that s_j+jt≠b for every j. Equivalently the actual starting residue −2b allows a shear with no multiple of p in the tuple. For N≤p there are exactly p−1 viable b: b=0 is impossible because the initial term is included, and each of the other N−1 sites rules out only one shear, since its index is nonzero mod p.

For p≤N≤2p−1 the sharp minimum number of viable b is **2p−N−1**. This is zero starting at N=2p−1. In particular, given a set of more than N−p+1 candidate starting residues, at least one survives; it is not enough to name just one.

Write N=p+k. Consider P(T,B)=∏_(0≤j<N)(B−s_j−jT) over F_p. Reduce each variable modulo T^p−T and B^p−B to get the same evaluation function, with each individual degree <p. The top homogeneous product, before reducing, is
```
∏_j (B−jT) = (B^p−B T^(p−1)) Q(T,B),
```
where Q has degree k and leading B coefficient 1. For k≤p−2 the coefficient of T^(p−1)B^(k+1) is −1 and survives reduction: all terms changed by reduction lose total degree, and this monomial already has degree N with both exponents <p. No larger B power can occur in the coefficient of T^(p−1), by the total degree bound. That coefficient polynomial in B therefore has degree k+1 and misses at most k+1 residues. For each of the other p−k−1 choices of b, the reduced P(T,b) is nonzero of degree at most p−1, so at least one t has P(t,b)≠0. This proves the count. At k=p−1 the asserted lower bound is zero.

Sharpness: choose s_j=0 mod p for j<p, and s_(p+i)=i+1 mod p for 0≤i<k. With integer lifts take p−1 half-gaps equal to p followed by k half-gaps equal to 1. For t≠0 the first p sites exhaust F_p. At t=0 the packet uses exactly k+1 residues, so there are only p−k−1 viable b, all at that one shear. This also verifies the all-blocking threshold with positive gaps. The marked prime’s start is not a priori among the viable residues.

Across a finite set of odd wheel primes, any choices of locally viable starting residues and their witnessing shears can be combined by CRT, separately in the starting residue and in t. The possible starting classes mod the product form exactly the product of local viable sets. Prime 2 just requires an odd start. When the start is free, all primes greater than N are automatically harmless, and only primes p≤(N+1)/2 can forbid all shears. This gives admissibility, not primality or consecutiveness. If the starting integer is fixed, primes greater than N can still obstruct particular realizations; the above automatic statement concerns unmarked admissibility, not a prescribed start.

## Two marked obstructions the free-start result does not touch

**Frozen prime 3.** At p=3, if the first entry is the prime 3 itself, exempt j=0 from the forbidden-zero test, but keep its residue fixed. Already for half-gaps (1,1,1) the fourth entry is 3+6(1+t), a larger multiple of 3 for every nonnegative shear. Meanwhile the packet is admissible with a free start, for instance t≡2 mod 3 and a nonzero starting residue. The failure is even below the unmarked blocking threshold (four points, threshold five).

**Normalized entrance.** For a fixed nonempty arithmetic parity interval I=[L,U]∩(L+2Z), the first fold e↦e+t preserves *exactly the same first-fold image* if and only if t=0 or t=L+U−2e, subject to e+t≥0 and positive gaps. Indeed the maximum image is (U−L)/2+|e−(L+U)/2| and reflecting the driver about the center preserves the full image. In contrast the transported entrance I+t always has exactly the same image under e+t. For half-gaps (1,1) and entrance {0,2}, only t=0 preserves the image {1}; this is blocked mod 3. The repaired gaps (3,3) actually occur at consecutive primes 47,53,59, but the same normalized entrance is no longer reset. The result there is {1,3}, whereas the transported entrance {2,4} resets. The [larger backward acceptance window](https://github.com/eliottcassidy2000/math/commit/321be9e74dffbf9b407326f46881203f502ccfed) can preserve a final output without preserving the first image.

There is also a distinct moving mark: if the marked entrance is the total charge W and the first driver alone changes by t, then W moves to W+t automatically. Apply the [backward zero-band scan](https://github.com/eliottcassidy2000/math/commit/92cf495a2599e8e69522e9c91bf9a4938d90e092) to the **unchanged tail**. If it stops within the tail, the credited suffix charge U is fixed and the top zero band simply translates by t. If the tail all passes, its charge is U and the enlarged whole rail resets precisely when e+t≤U+1. Thus compatibility with the moving top marker still requires a finite upper window for an entire-charge reset. It is not the same as arbitrary unmarked CRT freedom.

## Scope

These are sharp local wheel and fold statements, not prime supply. [Weil's translated consecutive-prime obstructions](https://github.com/eliottcassidy2000/math/commit/3b781d6699eec865c7d975c445860757b2d56bf5) likewise do not transfer to the frozen prime-3 apex. The [Chase–Hunter–Tao inverse analysis](https://arxiv.org/html/2607.08712v1) requires control of specific blocks in the actual array rather than only admissibility of manufactured gap rows.
