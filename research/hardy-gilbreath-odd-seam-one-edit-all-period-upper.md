# The odd-seam one-edit reset candidate works at every odd period

This proves the all-period **upper bound** for [Gauss's finite-tested candidate](https://github.com/eliottcassidy2000/math/blob/136d35470f13c50ea4bc14c3cee3a26e5dfee898/research/gauss-gilbreath-odd-seam-one-edit-reset.md). Optimality and uniqueness beyond the earlier exact cases are not claimed.

For m=2k+1, k>=3, write P=10, Q=100, A=P^(k-1)Q, D=Q P^(k-2) Q. Then

    00 A D^(k-2) Q A

resets after any one substitution or deletion. Its length is (m²+5)/2: 2+(2k+1)+(k-2)(2k+2)+3+(2k+1), as [Heraclitus independently counted](https://github.com/eliottcassidy2000/math/blob/0608f0108926a8a78341852f70b0e7f49cb600a7/research/heraclitus-gilbreath-odd-seam-one-edit-reset-uniform-proof.md).

## Clock and one-edit bounds

In the increasing integer phase lift, mark s_0=0 and s_r=2r-1 for 1<=r<=k. Extend by s_(r+k+1)=s_r+m, and give any phase i the floor rank r for s_r<=i<s_(r+1). Reading P sends every phase of floor rank r to s_(r+1). Reading Q does the same, followed by replacing rank 0 modulo k+1 by rank 1 in that turn. These facts follow directly by reading 1 then 0 on even and odd phases. Every two consecutive clock spacings sum to at least three.

An edited P read from a clock site advances by at most two places in the phase lift. Thus after it the floor rank is either the original rank or one more (the clean answer). Whenever this is followed by at least one clean P or by Q, the floor rank alone determines the subsequent output. In particular a one-edit P block inside a chain of P's followed by Q has the same final result as either the original chain or a chain with one fewer P. An edited Q read from s_r with 1<=r<=k-1 also stays within floor ranks r,r+1: it advances by at most three and the two spacings there sum to four. Thus when the *first* Q in D is edited it can likewise lose only one clock rank before the clean factors.

Two endpoint checks are useful for the *last* Q of a block. Starting from phase 0 (or any translate of it by m), one edited Q ends at phase at most 2 ahead, as inspection of the six edits of 100 shows. From phase m-2, a one-edit Q either stays at m-2 (if the initial 1 is spoiled) or reaches at least m and at most m+1: if the first 1 is read correctly, at least one of the following zeros survives. In particular it cannot end at m-1.

## Induction through the blocks

For 1<=R<=k-1 write O_R={1,3,...,2R-1}, and I_R={0,1,...,2R} union {m-2}. After 00 A, all clean images are in O_(k-1), and all one-edit images in I_(k-1):

- Clean 00 lands on the odd clock sites, ranks 1 through k. The clean rest P^(k-1)Q sends those to ranks 1 through k-1.
- An edit in the initial 00 allows arbitrary phase, but the clean rest sends every floor rank to rank k or a rank from 1 through k-1. An edit in a middle P cannot do more by the clock rule.
- For an edit in the last Q, its starting clock ranks are k,0,1,...,k-2 modulo k+1. The two endpoint checks handle k and 0; the other starts have phase at most m-6, and three advances end at most at m-3. This is exactly the required containment.

A clean D sends O_R into O_(R-1) for R>=2, and sends I_R into I_(R-1). In floor ranks, D sends 0 to k, sends each r from 1 through R to max(1,r-1), and fixes k (all ranks reduced modulo k+1). For one newly edited D starting in O_R, an edit in the first Q or in the middle P's produces the same final output as one of those ranks from r or r-1, hence stays in I_(R-1). If the last Q is edited, its starting lift ranks are r+k-1, r=1,...,R. At r=1,2 use the endpoint checks at m-2 and m. At r>=3 the start is m+2r-5, so the output lies from m through m+2R-2. This proves the one-edit containment for D.

After k-2 blocks, the clean image is contained in O_1={1} and the one-edit image in I_1={0,1,2,m-2}. Any edit in the final Q A is harmless since a singleton cannot split. Otherwise clean Q sends I_1 to {1,3}, and clean A merges those two ranks 1 and 2 to 1. This finishes the proof for arbitrary k, using containment only rather than an exact union of faulty images.

It remains open here whether any shorter robust word exists at larger m, and the proof gives no bound on integer Gilbreath differences or on prime occurrence.
