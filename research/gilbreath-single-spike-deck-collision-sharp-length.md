# Shortest single-spike local-deck collision for the Gilbreath apex

[Euler's fixed local decks](https://github.com/eliottcassidy2000/math/blob/5c913c2202171307463b42b0e1b964d55ad157c9/research/euler-gilbreath-fixed-local-decks-unbounded-apex.md) hide an arbitrarily large synthetic apex by moving one spike a single site. In that single-spike model the minimum length has a sharp dyadic formula. The position of the spike is constrained jointly by the ordered deck and the Pascal support; the entire interior is not equivalent.

Fix maximum deck width d≥1 and fix the first and last c≥1 cells entry by entry. Compare two positive constant-background tapes of the same length n, each with one spike of the same positive height A above the background, but at different sites. Put
```
k=max(d−1,c),   B=least power of two strictly greater than k.
M=B if B>k+1, and M=2B if B=k+1.
```
The least n for equal ordered contiguous decks at widths through d and different apices is exactly **M+k+1**. At that length the first two admissible spike sites k and k+1 give the collision. In fact exactly two admissible sites are hot, k and M, and **every** site between them is cold. For endpoints alone and d≥2 this reads
```
n_min = d + next_power_of_two(d)    if d is not a power of two,
n_min = 3d                          if d is a power of two,
```
where next_power_of_two here is the least power at least d. If one requires a whole d-cell collar at both ends, use k=d instead. Thus the requested physical collar is separate from the observable deck width.

## Deck locality fixes the admissible interval

Index the tape by 0,…,N, N=n−1. If n≤d, the deck includes the full word and there is no collision. Otherwise the offsets of the spike within length-d windows form the interval
```
[max(0,j−(N−d+1)), min(j,d−1)].
```
Any nonfull interval here determines j from its clipped boundary. Two distinct placements therefore have the same length-d deck exactly when both have every offset available, which is j∈[d−1,N−d+1]. Those placements automatically have the same decks at smaller widths. Equality of the two c-cell marked collars further restricts both placements to [c,N−c]. Hence the full admissible interval is exactly [k,N−k].

## The first live Pascal address

After one difference row the values lie in {0,A}; all subsequent differences implement XOR on that alphabet. The apex is A at j precisely when j is a bit-submask of N, by the Pascal carry rule. Write N=P+r, where P is its highest power of two and 0≤r<P. Every live address either lies at most r (does not use the top bit) or at least P (uses it); both r and P themselves are live. The admissible interval has a live address exactly when r≥k. Thus P>k and the first possible N is B+k.

If B≥k+2, at N=B+k the addresses k,B are live and every strictly intermediate address is dead. If instead B=k+1, the first possible N is 2B−1, whose binary digits are all ones. Its admissible interval consists of two live sites. For the next dyadic block P=2B the first N admitting a live interior site is 2B+k, where the gap between k and 2B has dead sites. This proves the stated minimum and the hot/cold classification. A direct scan checked all 2,048 width/collar pairs with 1≤d≤64 and 1≤c≤32.

For an even A divisible by the half-gap wheel W, moving the spike by one site retains span, both collars and every modeled residue modulo 2W: only the modeled integer between the two spike sites moves by 2A. The absolute cap A+2 with background 2 remains sharp for the all-even examples. This is an exact minimum inside the single-spike model, not a lower bound for general two-word collisions or a consecutive-prime construction.
