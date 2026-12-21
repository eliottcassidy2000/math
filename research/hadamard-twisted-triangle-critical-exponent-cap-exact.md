# Critical exponent cap for the twisted triangle return

For dyadic part m₀=2^(e−1), the weak point of the [exact fixed-exponent formula](https://github.com/eliottcassidy2000/math/blob/1fe2f9463d80faccf42b2dc4563c951626d3e8ee/research/hadamard-twisted-triangle-fixed-exponent-sharp-leading-cost.md) is d=1. With center exponent capped by 2^e, the exact minimum there is **2e bits for e≥4**. The small critical caps e=2 and e=3 cost three and five bits respectively. These facts, together with the elementary case and the known unrestricted construction at exponent 2^(s+3), describe all but one transition exponent per dyadic size.

As before use X=J−1 and the orbit subgroup of w; reduce to the dyadic return. If a nonzero term has coefficient valuation e−a, then the last a 2-layers have total rank at least 2^(a−1)+1. For a=1 that forces 2e bits. For a≥4, their biggest rank is ≥3, so the cost is ≥3(e−a)+2^(a−1)+1≥2e. At a=2 or a=3 the sole possibility below 2e when e≥4 is the invariant-factor type C_(2^e)×C_(2^(e−1)): for a=2 the top ranks must be (2,1); for a=3 they must be (2,2,1), because if the largest rank is 3, the earlier e−3 layers already give total ≥3(e−3)+5≥2e. In both cases every remaining earlier rank must be 2. Thus a hypothetical smaller center has this specific two-rail type.

A 2-element J on this group is represented by a matrix
     
    [u   2b]
    [c    v]
     
with u,v odd. Write K=J²−1. Its diagonal and lower-left entries are even and its upper-right entry is divisible by four. In J⁴−1=2K+K² each diagonal contribution K_ii(K_ii+2) is divisible by eight, and the cross product of the off-diagonals is divisible by eight. Thus the whole top row of J⁴−1 is divisible by eight and the bottom row by four. Each additional squaring raises both row divisibilities by at least one: for the square of the deviation, those row valuations are at least the old row valuations plus the minimum valuation of all its entries. After e−3 more squarings J^(2^(e−1)) is the identity. It cannot send w to w+z at the required return. Taking the 2-part of a general rotation loses no return-order obstruction.

For attainment at 2e bits use additive (Z/2^e)[X]/(X²), w=1 and J=1+X. Then J^(2^(e−1))w=1+2^(e−1)X. For e=2 the exact exponent-four result gives three bits, and for e=3 the elementary center gives five; the unrestricted orbit bound and the exclusion of order-16 centers for m₀=4 give the matching five-bit lower bound. In both small cases attain with the elementary Jordan chain of dimension m₀+1. The usual class-two triangle attachment converts each center construction to a full rotating marked carrier.
