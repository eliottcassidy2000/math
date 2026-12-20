# Two signed Brier exclusions by hand

This replaces the two exact-cover searches (210 calls) in the [fixed period-240 19-guard proof](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md). The other 103 pairs still use the original capacity check.

The new orders are 16,48,48,80,240,240. Their minus and plus residues differ by half the order, always a multiple of 8. In both exceptional omissions minus holes are 7 mod 8 and plus holes are 6 mod 8. Thus a guard can hit holes of only one sign. The order-240 guards each hit at most one.

## Omit 241 and 61681

There are 22 minus holes and two plus holes (78 and 198). Minus fibers mod 48:
- 7: 7,103,151,199
- 23: 23,71,119,167
- 39: 39,87,183
- 15: 63,159,207
- 31: 31,79,127,223
- 47: 47,143,191,239

For orders 16,48,48,80, the four maximum capacities are 11,4,4,3, obtained by reducing the displayed holes. To cover 24 holes, every guard must reach its maximum, so these four must work on the minus side and the two long guards must take the plus holes. Order 16 covers one wing (7 or 15 mod 16); the other wing has three mod-48 fibers of size at least three. Two order-48 guards leave one fiber untouched. An order-80 guard hits at most one point of that fiber because lcm(48,80)=240. Impossible.

## Omit 61681 and 4562284561

The 14 minus holes are 23,39,47,63,71,87,119,143,159,167,183,191,207,239. The plus holes 18,78,138,198 are distinct mod each of 16,48,80. At least two short guards must be allocated to plus. The minus capacities of the four short guards are 7,4,4,2 by direct reduction. Hence at most 7+4+2=13 minus holes can be covered, even crediting both 240 guards to minus as an overestimate.

The obstructions are different: a signed budget excludes the second, while intersecting partitions exclude the first. Neither proof bounds unconstrained Brier coverings.
