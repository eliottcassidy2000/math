# Four optimal omission-order packets need only 2N−6 binary symbols

In [Heraclitus's whole-order erasure model](https://github.com/eliottcassidy2000/math/blob/7d6cea3b16e5139311b8988d4a52f0123fb1fb65/research/heraclitus-gilbreath-whole-order-packet-distance.md), distinguish packet count from total binary payload. Fix even N=Q+2, Q a power of two at least 4. Write the N−2=Q adjacent XORs of the interior points as (L,z_1,...,z_b,R), with b=Q−2. There are exactly four orders in the unique minimum distinct one-erasure bank: **1,2,3,4**. Before transmitting each packet, allow arbitrary binary linear combinations of the reports from that order only. The exact optimum payload for recovering all bits from any three packets is **2Q−2=2N−6**, two bits less than duplicating the register.

## What the four orders observe

The [literal swap and base formulas](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md) give these row spaces:
- Order 1: L and R.
- Order 2: L, R, and C=z_1+...+z_b.
- Orders 3 and 4: all the z bits and neither boundary bit.

For order 1 the adjacent-swap submask must be exactly the edge index j, and the only hits are 1 and Q. Order 2 has the same swap mask by the even-width pair identity. For the base formula, use the first m available interior sites for the omission pattern. At order 1 the two nonzero values are at positions Q,Q+1, so its cumulative edge mask is just R. At order 2 they are at 1,Q: the remaining tested pair of indices at positions 3..Q sums to Q and intersects unless the first index is Q, while at position 2 the test is 2 & (Q−1)≠0. The base edge mask is therefore L+C. Orders 3 and 4 cover the central strip by the all-width bank theorem. The two boundary swaps are disabled at m≥3. Their base row cannot see edge 1 because the left Pascal index at position 1 is 2−m<0. It cannot see edge Q because the value at the last interior position is zero (right index 1−m<0), and the sum of all interior values on the base row is even. The latter also follows because every nonempty difference row on constant inputs vanishes and both endpoint coefficients are zero in these positive-order contrast reports.

## Packing and lower bound

Transmit:
1. (L,R).
2. (L+C,R).
3. All z bits except z_1.
4. All z bits except z_2.

If order 1 is erased, orders 3 and 4 together recover z, so order 2 yields L,R. If order 2 is erased, order 1 gives both boundary bits. If either top order is erased, the first two packets give C, which reconstructs the one missing z bit. This needs 2+2+(b−1)+(b−1)=2Q−2 bits; already at N=6 the optimum is six, not eight.

For the lower bound, each of the first two packets needs at least two symbols: erase the other and the top packets know nothing of the boundary bits. Even fully read, the bottom two packets jointly span at most three directions. Erase order 3 or 4 in turn: each surviving top packet must carry at least Q−3=b−1 symbols to complete rank Q. Adding these four requirements proves sharpness.

This is a payload result conditional on the optimal count of four distinct packets and one flagged loss. It neither measures integer overflow nor provides a prime-tape certificate.
