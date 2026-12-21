# Coarse endpoint data miss an isolated normalized Gilbreath apex

**Exact bounded obstruction.** At the actual prime anchor 159,999,997, there are two positive synthetic half-gap continuations of width 4,080 and cap 3,465 that agree on the exact endpoint after every eight gaps, on the first two weighted moments within each such block, and on every cumulative prime-site residue modulo 1,155. The reference residues can be taken from the actual consecutive-prime continuation. Within the continuations their normalized integer apices differ at exactly width 3,977. The original prime-2 wall is unchanged. The continued tapes are synthetic, not asserted to consist of consecutive primes.

## 1. Inverting the finite Pascal observation

For background on the absolute-difference array, see [Odlyzko's computation](https://doi.org/10.1090/S0025-5718-1993-1182247-7). The [two actual ancestors and Lucas cliff](https://github.com/eliottcassidy2000/math/blob/3e495bb6131d3659732ead8a0e26d8d379ef5b18/research/littlewood-gilbreath-3976-4081-two-anchors-lucas-cliff.md) give the integer cooling estimate and forward read. Here we invert the read all at once, as suggested by the [full-kernel observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the observed subspace and the whole set of invisible changes are different objects.

Let I=[N,N+w-1] index the appended half-gaps, with all old entries fixed. Write a for a parity difference between two raw tapes and b for the resulting parity differences of their leftmost normalized apices as width grows. Absolute differences become sums modulo two. From the binomial product decomposition modulo two, b_j=sum_{i in I, i subset j} a_i, where subset means binary submask. The same map sends b back to a. In its square, the coefficient from i to j is the parity of 2^popcount(j XOR i) if i is a submask of j, zero otherwise. All intermediate masks are numerically between i and j and remain in I. Thus an isolated apex change at position t forces the **unique** raw parity change at every supermask of t in I, and nowhere else.

If N is aligned to B=2^k, the XOR of each complete raw block of length B is equivalent, jointly, to the apex parity observations at those block endpoints. Indeed the low k endpoint bits are all 1, so the high words give a smaller unitriangular Pascal read on the block XORs, with the older contribution fixed. Up to one final incomplete block, the hidden space has dimension w-floor(w/B). This is a parity statement. The next construction also preserves the exact block sums and two more moments.

## 2. A named actual ancestor and matched modular data

Use N=8,974,456 and w=4,080. The isolated change is at t=N+3,976=8,978,432=137*2^16, the index of gap 3,977. The supermasks in I are exactly t through t+103. Thus exactly 104 raw gap parities must change: the last thirteen complete eight-gap blocks. No smaller number of changed raw parities can give these same apex differences. Width 3,976 does not change; it ends immediately before this tail.

On each of those blocks let eps_r=(-1)^popcount(r), r=0,...,7. The polynomial sum eps_r X^r=(1-X)(1-X^2)(1-X^4) vanishes to order three at 1, so sum eps_r r^d=0 for d=0,1,2. Set M=3*5*7*11=1155. For each position choose a raw baseline half-gap in [M+1,2M] in the residue class of the corresponding true half-gap after the anchor, or in any reference residue class if no prime data are needed. In the second tape add M eps_r at the changed sites and zero elsewhere. Both tapes are positive and bounded by 3M=3465. Because M is odd, precisely the required 104 parities change. Each block preserves the exact sum and the first two weighted moments. Both tapes give the same cumulative residues as the reference at *every* candidate prime site modulo M, not only at block ends. Their absolute block endpoints agree with one another, not necessarily with the actual reference prime endpoints.

The existing 4,081-width ancestor certificate applies to both tapes by extending them with any cap-compatible last gap. It makes the normalized apices of the appended widths binary, so a parity change at width 3,977 is a genuine change of normalized integer apex, while equal parity at all other appended widths means equal apex. It separately keeps the original prime-2 wall equal to one. Neither result gives prime adjacency, nor rules out a certificate using larger moduli or actual fine-scale sizes.

Small parity replay (Python):
```python
N, w, t = 8974456, 4080, 8978432
P = [i for i in range(N, N+w) if i & t == t]
assert len(P) == 104
assert [j-N+1 for j in range(N, N+w)
        if sum(i & j == i for i in P) % 2] == [3977]
assert all(sum(j <= i < j+8 for i in P) % 2 == 0
           for j in range(N, N+w, 8))
assert all(sum((-1)**r.bit_count()*r**d for r in range(8)) == 0
           for d in range(3))
```
