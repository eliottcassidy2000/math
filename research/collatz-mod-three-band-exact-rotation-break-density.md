# Below the sixfold peak, broken ternary seams have an explicit rotation density

Strengthen the qualitative forced-break consequence of the [sixfold peak theorem](https://github.com/eliottcassidy2000/math/blob/f1378a224e3ea8cd5ffce925db4d42a21f86b1da/research/collatz-persistent-mark-sharp-sixfold-peak-and-break-density.md). For a fixed shortcut peak cap 3<C<6, put α=log₃2, ρ=log₄(3/2), and w=log₄(C/(3/2)). Thus 1/2<w<1. The exact limiting minimum fraction of even halving depths in arbitrarily long finite segments confined to a sufficiently high band of ratio C is
```
2 min(ρ,1−w).
```
Limits are understood with the band height taken arbitrarily large for each finite length. Both signs attain the same limiting fraction; no claim about a single infinite confined orbit is needed.

Ignore the signed carry initially. Write the log₄ of the odd-source ratio as z_j. Outgoing shortcuts force z_j∈[0,w], after translating the log band. Each odd-to-odd map advances z by ρ modulo 1/2, regardless of its depth. Put u_j=z_j mod 1/2, a rotation of period length 1/2. A point u in the interval J=(w−1/2,1/2) can only occupy the lower sheet, while outside J either representative is available.

To minimize even depths, track the sheet on the full rotation by ρ modulo 1, and flip it only when the desired target sheet is not allowed. Equivalently, along the circle of length 1, a forced event is a visit to either J (the actual height must use the lower representative) or J+1/2 (the same lower-height condition now requires the opposite sheet relative to the pure rotation). The number of required flips equals the number of alternations between the two colors in the induced itinerary on J∪(J+1/2).

This yields an exact, computable density **but not in general the simple expression above**: it is the Lebesgue measure of points in J∪(J+1/2) whose first return to that union under rotation has the other color. The induced rotation can have more than one return time, which must be kept in the count. In particular the exact density is a return-map quantity, not just the measure of the forbidden arc. The simple expression at the start is not asserted until the induced colors have been computed.
