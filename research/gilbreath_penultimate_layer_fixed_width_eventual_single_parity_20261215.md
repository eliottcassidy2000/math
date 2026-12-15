# Every fixed narrow width eventually needs one parity in the penultimate address layer

**Exact parity barrier, for the address count at ONE layer, not the total bit budget.** Extend the [two-output transition](https://github.com/eliottcassidy2000/math/blob/25ff7a238a528c2722d6bd3fb7c110e02fbd16b0/research/gilbreath_penultimate_carry_layer_all_two_output_extremizers_20261215.md). At depth N=2^k (k≥2), take modulus 2^k, retaining offsets with at most k−2 borrows. Put M=N/2, R=N/4. The single-start full triangular count, before dropping the last layer, is F=N(N+1)/2.

## Mixed parity cannot beat the full single-start count

The only holes in an individual row occur at u=M+2a, 0≤a<R. They have offsets 2j+1 with 0≤j<R and j containing all set bits of a. Indeed a maximum chain of k−1 borrows must begin at bit zero, survive through bit k−2, and clear at the high bit; the middle row ones force the corresponding offset bits to be one. Other rows have no holes.

For two starts of odd separation g, the overlapping part of their full intervals has **no holes**, since one translated hole set has opposite parity to the other. In row u, the full union gains min(g,u+1) relative to a single full interval. In a hole row it loses at most 2 min(g,u+1) addresses from the two fringes, including when the intervals do not overlap. Pair each even hole row u with row u+1; the gained addresses on those two rows are at least 2 min(g,u+1), paying the possible loss. The other rows give a strictly positive gain. Thus every mixed-parity bank uses **more than F addresses**, since it contains such a two-start subbank. This bound is uniform in the size and span of the full bank.

## Exact interior holes for any fixed even bank

Translate the starts to 2S with 0∈S, and put s=max S. Choose L=2^b>s, assume R≥L, and put h=k−2−b. A site covered by every full start interval is a hole precisely when all translated offsets are holes. In a hole row u=M+2a, such a site must be x=2j+1, s≤j<R, with a contained bitwise in every j−v, v∈S. Write j=LJ+r. Define the lower record Z_r as the bitwise AND of ((r−v) mod L) for v∈S. Then the exact number of these common-interior holes across the entire bank is
```
I(S) = 3^h · sum_{r=s}^{L−1} 2^pop(Z_r)
       + (3^h−1)/2 · sum_{r=0}^{s−1} 2^pop(Z_r).
```
Without a low borrow every high block is J and the count of possible high parts of a, summed over J, is 3^h. When r<s, both J and J−1 occur (0 and s belong to S), and require J≥1. The high AND is J&(J−1): classifying J by its least set bit gives the sum 1+3+…+3^(h−1). Lower choices multiply by 2^pop(Z_r). This counts the interior contribution without approximating the fringe.

Fix width t≥2 and take S={0,…,t−1}. For every sufficiently large k, the displayed I(S) grows faster than (2N−1)(t−1), while the latter is exactly the extra full-address count of the gap-two strip before subtracting any holes (each gap is 2). It follows that **every optimal width-t placement has one parity** from that depth onward, with an explicit sufficient cutoff. No assumption that its gaps must all equal two is made. For two outputs the bound gives a sufficient depth 512, whereas the exact transition is already 256. The pair formula and the even-bank interior formula were independently checked on 165 small choices of shapes/depths.

The distinction is akin to the [fixed-section Witt shortcut obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3c1c523b29273b7ebb38d8dbdf9bb4f97553a5fc/notes/marked-witt-unit-return-two-stride-incompatibility.md): moving everything to one parity preserves a missing mark, but can worsen another budget. Here the parity restriction does not imply any saving in cumulative correction bits, any law for actual prime signs, or a result at the wall from 2.
