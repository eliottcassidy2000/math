# Two dead coordinates, and no more, in the minimum first-source blind reference

In the mixed fourth-bit experiment at width P=2^d≥8, an eligible gate (u,i) has even unsigned downstream count. A pair of eligible gates with an odd Lucas bridge gives the earlier gate's parity mask iff the later gate is active (signed downstream count divided by two is odd). Start from the [sharp first-source blindness result](https://github.com/eliottcassidy2000/math/blob/99d6051e774404ea588ea35bb09f62ee084c6419/research/gilbreath-mixed-first-source-sharp-multimark-blindness.md), with marks allowed only on the left boundary.

**Exact rank.** At the minimum-cardinality reference blinding source 1, put negative signs at even heights 4,6,…,P−2 and nowhere else. The mixed span is exactly the entire even space on sources 3,…,P−2, of rank P−5.

**Extra marks.** In any left-boundary reference that already blinds source 1, source 2 stays blind iff every boundary height congruent to 1 mod 4 in 5,…,P−3 is positive. The signs at odd heights congruent to 3 mod 4 and at height 2 do not enter this second condition.

## Exact rank at the minimum reference

The starting proof excludes sources 1 and 2. To span what remains, first lift both gates of each half-width all-positive experiment by (u,i)↦(2u,2i+1). The unsigned downstream valuation is unchanged (the binomial arguments add complementary low bits), and the bridge is unchanged by Lucas. The negative marks cannot change any lifted later activation: b−2v is even and a lifted index is odd. Thus the [positive mixed-span theorem](https://github.com/eliottcassidy2000/math/blob/466f5d90d032003507723f71bfffce717dd5b4b5/research/gilbreath-paired-invisible-edits-full-fourth-bit-span.md) connects every odd interior site 3,5,…,P−3 for P≥16. At P=8 the one edge {3,5} is given directly by (2,3) followed by (3,3).

Now attach every even site using the earlier gate (1,i) for odd 3≤i≤P−3. For any j=3 mod 4 with 3≤j≤P−5, the later gate (P−j−2,j) has unsigned downstream count binom(j+1,j)=j+1, divisible by four. Exactly one negative boundary gate affects its activation: b−(P−j−2) must be odd, at most j+1, and contain j as submask, forcing the difference to equal j, i.e. b=P−2. Thus this later gate is active. For i=3 mod 4 choose j=i; the bridge is 1. For i=1 mod 4 choose j=i−2; the bridge is binom(P−i−1,2), which is odd since P−i−1=2 mod 4. Both yield {i,i+1}, attaching every remaining even site. The rank is exactly P−5.

## The second coordinate test

Once source 1 is blind, no eligible later witness at index 1 survives. The only other possible later index for an earlier mask seeing source 2 is 2. At index 2 every eligible later gate of height v≥3 can be reached by the earlier (2,2), which is eligible and sees source 2. The eligible heights here are v=2 or 3 mod 4. The forced even marks already cancel the unsigned activation, as in the starting proof. The odd marks which can flip it are exactly heights b=1 mod 4 with b≥v+2 (equivalently b≥v+3 when v=2 mod 4). Running through v=3,7,…,P−5 gives the suffixes beginning at 5,9,…,P−3. All activation bits are zero iff these suffixes have even parity, which by consecutive differences is equivalent to every one of the listed marks being positive.

The second-coordinate criterion was independently checked for all odd mark choices with the required even marks at widths 8, 16, and 32 (4, 64, and 16,384 cases before freely choosing the irrelevant height-two mark). This is frozen paired-experiment rank, not the arithmetic realization of such a reference by prime gaps.
