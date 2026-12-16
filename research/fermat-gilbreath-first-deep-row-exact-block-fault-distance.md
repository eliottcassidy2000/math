# The first deep row is an exact block repetition code at the blind seam

In the frozen fourth-bit paired model take P=2H>=16 dyadic and the sole negative mark (3P/4−1,0). The reflected reference has the same result. Assume the reports with later height at most H are correct; an entire packet from one later gate at height H+1 may be wrong or erased. **The exact block distance at that first deep row is P/8.** Thus it corrects e bad deep-gate packets and s erased deep-gate packets precisely when 2e+s<P/8 (in the usual worst-case guarantee). This does not model a fault in a shared earlier singleton raw read.

[Littlewood's depth theorem](https://github.com/eliottcassidy2000/math/blob/ec687abacdcae3763b3a159ff65f4ce74398ce10/research/littlewood-gilbreath-blind-sign-mixed-edit-depth-caps.md) shows no shallower active later witness touches either of the central sources. Its within-half trees certify connectivity within L={1,…,H−2} and R={H+1,…,P−2}. The shallow graph has no other edges between these blocks: active later intervals below H lie within one half and miss both central sites, and height H has no invisible gates. Consequently precisely three bits remain after the shallow transcript, the relative constants on L, {H−1}, {H}, R modulo a common constant.

At height w=H+1 the invisible later gates have odd column k. Indeed their unsigned row is H−2, whose binary representation has only its low bit zero apart from leading zeroes. Taking k even yields an odd count. For k odd, subtraction from H−2 borrows exactly v₂(k+1) places. The single mark cannot affect an odd k: v−w=H/2−2 is even. Hence the active columns at this height are precisely k=1 mod 4, 1<=k<=H−3, totaling H/4=P/8.

Every one of these k witnesses the same three earlier pairs:
* g=(2,H−2) gives {H−2,H};
* g=(2,H−1) gives {H−1,H+1};
* g=(4,H−2) gives {H−2,H+2}.

These earlier gates are invisible by Lucas (their start index has the marked height bit set). The first two bridges use w−2=H−1, so every nonnegative offset i−k fits. The last uses w−4=H−3: its only zero digit below the top is the bit of value 2, and H−2−k has that bit zero because k=1 mod 4. Contracting the trusted shallow blocks, the three edges are a tree on the four remaining vertices. Each active later gate therefore gives an invertible three-bit read on the unresolved quotient.

For every nonzero quotient difference every active gate packet changes. There are exactly P/8 such packets, so the distance is both at least and at most P/8. At widths 16,32,64,128 the distances are 2,4,8,16. At P=16, one deep-gate erasure is correctable but a bad deep-gate packet is not. At P=32, one bad deep-gate packet is correctable already at minimal possible later depth, conditional on the shallow tape.

## Comparison with physical paired-bit distance

Ramanujan's [weighted cut code](https://github.com/eliottcassidy2000/math/blob/76e574453d3f3f18f050aa5757d4fffa9ef89495/research/ramanujan-gilbreath-mixed-reference-pair-error-distance.md) instead counts each (g,h) as separately corruptible. Its full graph has an endpoint cut of weight P/4−1. If the later cap is C=H+t, t>=1, the unaffected endpoint has cut weight at most min(P/4−1, floor((C−1)/4)): its unsigned active later heights are 5,9,…,P−3. Using the exact graph replay from that note and stopping at cap C, the first deep row gives paired-bit minimum cuts 2,4,8,16 at widths 16,32,64,128 respectively. These finite full-graph checks do not prove a general full-graph cutoff law with untrusted shallow reports.

The result is a fault-distance statement for frozen auxiliary reads; it does not assert editable prime-gap tapes.