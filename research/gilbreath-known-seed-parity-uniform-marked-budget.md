# Known seed parity separates working bits from interval overhead

In the [uniform marked fold readout](https://github.com/eliottcassidy2000/math/blob/a32eda3d7afe3bddfe01039f990779e71c64b0e6/research/gilbreath-uniform-marked-exact-mixed-precision-budget.md), suppose every seed parity is known in advance, as in the anchored prime-gap parity profile (one odd followed by evens). The menu still works for every supplied strict comparison sector and every positive integer tape of that parity. It is not required to identify actual prime tapes or their comparison sectors.

Let n>=2 be the depth and L=2^popcount(n+1). With ordinary interval readings modulo 2^j at price j, the sharp total to recover the apex mod 2^h is

    h=1: 0
    h=2: L
    h=3: 2n+L/2
    h>=4: (h−2)(n+1)+n+L/2.

The unchanged cost for h>=4 is real: knowing parity removes a working level but does not spare transmission of the low bit of the tree edges in an ordinary residue read. If a read may omit this known low bit, the optimum instead is exactly the original unrestricted budget at h−1.

Proof: write each input a_i=b_i+2u_i with b_i fixed at 0 or 1. In each strict marked comparison sector the apex is an integer linear functional l. Its known b contribution can be subtracted; the remaining target is l(u) modulo 2^(h−1). An ordinary j-bit interval query on a returns exactly j−1 unknown bits of the corresponding query on u. No information about u comes from j=1. For lower bounds the full residue perturbations of u remain available in every strict sector: start with a positive open-cone interior witness and multiply it by a large multiple of 2^h, then add bounded representatives of b+2u without changing any sign. Thus the same connectivity obstructions apply to the effective h−1 levels. Their minimum work is the original budget at h−1. The number of used intervals, which is also the unavoidable cost of their known bits, is at least L/2, n, or n+1 for h−1=1, 2, or >=3 respectively. The nested matching and parity forests of the original construction attain both lower bounds simultaneously.

The contrast is between a read protocol and its arithmetic input: subtracting the known first digit cuts the effective precision by one without changing the sector matrix, but only the protocol determines whether that known digit still costs a bit.
