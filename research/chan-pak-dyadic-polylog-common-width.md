# Quadratic logarithmic common width on dyadic Chan–Pak charts

The [common-width seam theorem](https://github.com/eliottcassidy2000/math/commit/7ffa21afbd5a04fa562d8a490b3a49d3901de1ef) gives O(N log N) for arbitrary N. On N=2^a, the zero-ended moves A(p,u)=(2p,u), B(p,u)=(4p+1,u−p) give a direct bit-by-bit compiler using exactly 2a²+6a+3 bits of shore width.

Start with prefix 10, then a zero bits, reaching p=0 with the original u. For j=0,...,a−1, pick one of two equal-length words:
   
    B A^j B A^(2a−j)       or       B A^a B A^a.

Each uses 2a+4 bits, returns p=0, and its u increment is either −2^j or zero. The a choices generate all u residues independently with no carry uncertainty about p. Finally append an (a+1)-bit binary word of value 2p; it reaches the desired p and has a known u increment independent of u, which is compensated in the loop choices. Starting from p=0, prepending any necessary extra zeros leaves both coordinates unchanged, so the same theorem holds at every larger exact common width. With fixed partner 110 use H=11+10u+24p; for fixed p the odd H residues mod 2N already follow because 5 is odd.

The resulting proved width is 2+a+a(2a+4)+(a+1)=2a²+6a+3. This replaces the exponential bound on dyadic charts without assuming that the short-loop sumset always covers. It does not imply exact positive integer realization. Archive bridges: the [odd-prime return clock](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed) has a complementary translation on a marked fiber; the [position decoder](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) is the analogous exact effect of inserting a bit gap; the [signed three-gap index](https://github.com/eliottcassidy2000/math/commit/586f7c3af9f9f424e9d821037cbd104605f7032c) separates address bits from the numeric value they index.
