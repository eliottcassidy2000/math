# An unconditional log-star rate for the named Gilbreath last lane

**PROVED.** Fix a power of two P and a depth T. The genuine prime prefix through X forces at least
```
(1/2) log* X - O_(P,T)(1)
```
odd half-gap driver entries at depths t≥T with t≡−1 mod P on every later right edge, even for arbitrary increasing odd-integer continuations. Here log* uses natural logarithms and stops at 1. The estimate is very slow; it implies neither a next-prime gap comparison nor control of unbounded hot-driver depths.

This combines the [localized opposite-run certificate](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md), the [last-lane divergence](https://github.com/eliottcassidy2000/math/blob/4f5892649e2414d2086bbc70325a39c70b57afc5/research/gilbreath-prime2-dyadic-last-lane-diverges.md), and the uniform-in-length range in [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://arxiv.org/html/1405.2593). Maynard's input concerns strings of actual consecutive primes, not strings of all wheel survivors.

## A valuation shell with double-exponential prime cutoff

Write L=2^k, and choose a universal constant A sufficiently large. Put Y=exp(exp(A L)). Apply Maynard's theorem with modulus 4, each specified reduced residue, and L consecutive primes, at each of Z=Y²,Y⁴,Y⁸,Y¹⁶. The theorem includes L in its allowed range on every application. Its lower bound for the number of starts is at least Z^(3/4) for L sufficiently large: the logarithmic loss from the denominator is O(exp(C L)), negligible compared with log Z since A>C, and the prime-counting factor has logarithm log Z−O(log log Z). There are at most 2 sqrt(Z) possible starting integers up to 2 sqrt(Z), so an allowed run starts above that point. The short diameter in Maynard's result also ensures that the run ends by 2Z.

Choose residues 1,3,1,3 at the four applications. The four resulting runs, each of length L in prime indices, are ordered and disjoint. Group them into the first two and the last two runs. Their entire index span is smaller than 2Y¹⁶, since this upper-bounds even their prime values. Pick H as the least power of two strictly larger than 2Y¹⁶. For every continuation choose the pair that does not cross a boundary between consecutive H-blocks in the reversed index coordinates n−i. Such a pair exists because the pair spans are disjoint and the entire span is less than H.

In the two runs in this pair choose the observations whose reversed coordinates are 0 mod L. Their high digits above the H cut are equal, and the low digits below the L cut vanish. Their prime-residue bits are opposite. The inverse Pascal identity and Lucas's submask criterion imply that some nonzero source-point coefficient at depth d distinguishes the observations. Thus L divides d, but H does not: otherwise the term either vanishes at both sites by its low digits or agrees by its identical high digits. The half-gap depth is t=d−1, so the pair certifies one odd entry in the half-gap valuation shell
```
log2 L <= v2(t+1) < log2 H.
```
The prime prefix used is bounded by H. For an absolute C, the chosen H is at most exp(exp(C L)); absorbing the factor 32 in the inner scale requires only an increase in C.

## Stack disjoint shells and invert the recursion

Choose initial L_0 dyadic, at least P, T+1, and the fixed Maynard threshold. Take L_(j+1)=H_j from the previous shell construction. The shells are disjoint; every witness remains in depth class −1 mod P beyond T. All prefixes used for the first j shells are contained in the primes through L_j. The upper recursion is L_(j+1)≤exp(exp(C L_j)).

To invert it without losing an extra iterated logarithm per stage, take B≥2C and L_0 large enough. For every L≥L_0, B exp(exp(C L))≤exp(exp(B L)). Set U_0=B L_0 and U_(j+1)=exp(exp(U_j)). Inductively B L_j≤U_j. Thus as soon as X≥U_j the first j disjoint shell certificates are all available, and log* U_j=2j+log* U_0. This proves the stated uniform rate. The dependence of the additive constant enters only through the starting shell, not the endpoint phase. A separate fixed-depth count from any earlier anchor must not be added unless its support is disjoint from these shells.

The quantitative obstruction remains substantial: the actual next half-gap can live on an entirely different scale. The value of this result is that the qualitative argument can be made constructive in valuation shells with a universal recursion instead of a separate compactness search at each endpoint.
