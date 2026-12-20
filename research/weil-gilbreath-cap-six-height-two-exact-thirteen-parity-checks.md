# Cap-six height two: an exact thirteen-check filter on the 64-period shadow

The [ternary cutoff at depth 51](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md) and the [persistent-one criterion](https://github.com/eliottcassidy2000/math/blob/a629e129f3bf2dee5862df4efa5e3aaa97e8f2/research/littlewood-gilbreath-ternary-cooling-persistent-one-barrier.md) give a sharper filter than parity matching at distance 64 alone. For cap-six half-gaps at prime sites above 19, and an apex of depth d≥64:
1. The original d+1 parity bits must be 64-periodic on the whole finite cone.
2. XOR the four 16-bit quarters of the first period. That folded word must be four repeats of **one even-parity four-bit word**. Exactly eight folds pass.
3. Once both tests pass, use a single Lucas xor of the halved even entries at depth 51. This last test is necessary and sufficient for a height-two apex.

Thus precisely 2^51 of the 2^64 original parity periods pass the parity-only filter. The necessary code retains 51 free bits, not 64. This is a filter on height two, not its exclusion on actual consecutive primes.

## Proof

For a ternary input word, a height-two output can only come from a height-two parent and a zero parent. Induction forces every base entry in the height-two parent's cone even. The other parent's parity is a Pascal xor whose missing endpoint has coefficient one, so that endpoint must also be even. This proves that the entire base must be even. Conversely, an all-even base, divided by two, uses XOR throughout.

Let S be forward shift within the raw parity word b, and put D=1+S over the binary field. A height-two apex requires D^51 b=0 everywhere it is defined on the finite word. Then D^64 b=D^13(D^51 b)=0 on its shorter domain. Since D^64=1+S^64, the original word is part of the periodic extension of its first 64 bits.

On the periodic extension, D^48=(1+S^16)(1+S^32) computes exactly the folded 16-bit word f, repeated four times. Hence D^51 b=0 iff D^3 f=0. On the finite cone of length at least 65, initially at least 14 consecutive values of this latter 16-periodic row vanish. In fact the row D^51 b has period 16 and is in the kernel of D^13 on the extension because D^64=0 there. Thirteen consecutive zeros already force all entries zero by the monic recurrence D^13 (whose constant coefficient is also one). This handles the short edge case d=64, where a full 16-term scan is not available. Now D^3 f=0 implies D^4 f=0, so f repeats every four bits; D^3 sums those four bits. This proves the equivalence and the eight masks. Folding is a surjective linear map from 64 bits to 16, with each fiber of size 2^48, so the code has 2^51 words. Equivalently an initial prefix of 51 bits determines every passing finite shadow.

When the parity filter passes, the cooled depth-51 base takes values in {0,2} throughout the cone. For s=d−51, the apex is 2 iff the XOR over indices k with (k & s)=k of the depth-51 values divided by two is 1. These are at most 2^popcount(s) marked entries. Direct replay compared the raw cyclic D^51 test and the stated quarter-fold test on all 65,536 folded words; both passed the same eight. Independently, all ternary words of lengths 1–11 gave precisely 2^(n−1) height-two apices at length n, with no apex 2 from a word containing a 1.

The [distance-64 endpoint test](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md) remains convenient. The additional 13 checks specify exactly which distance-64 shadows can pass at the earlier depth 51, before inspecting any height-two marks. They do not remove the cap or address the prime-2 wall.
