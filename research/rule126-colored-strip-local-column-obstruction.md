# A fixed monomer-to-column bit map cannot realize the Rule 126 crossing tilings

The [cross-reset recurrence](https://github.com/eliottcassidy2000/math/blob/a72340d1900124f7318f8bc5ef25eff2063ff287/research/heraclitus-rule126-cross-reset-triples-total-recurrence.md) counts strips with three monomer colors and two domino colors. Can that coincidence preserve the physical column bits by assigning each monomer color one fixed bit? No, even if the rest of the coding of the reset addresses is unrestricted.

Index the final block by length 2X with X=2^m and columns x=X+s, 0≤s<X. Suppose a width-m strip tiling is mapped bijectively to the crossings at that block, and whenever the tiling is all monomers its column s is obtained by concatenating the fixed bits of its monomer colors (in either order). The three width-one tilings require two colors with bit 1 and one color with bit 0: the two physical columns have counts 1 and 2. At width m the two bit-1 colors alone give 2^m different all-monomer tilings, all forced into the last column s=X−1. But the exact last-column crossing count is only **m+1**. Already m=2 contradicts injectivity. This argument says nothing about a stateful, nonlocal, or column-remapping bijection.

## Last-column law

In the reset-address chart, write the earlier offset as e, the middle as X+u and the last as 2u−e. The light cone says e+s<X, so at s=X−1 we must have e=0. Let x=2X−1. The live mask for the middle address becomes

    u & floor((X−1−u)/2)=0.

These are exactly the [Stern-set points](https://github.com/eliottcassidy2000/math/blob/cad0e1230912373004b81e7d7b7e91834f287f87/research/rule126-stable-cross-reset-lag-stern-progression-sets.md) u=X−2^j for j=0,…,m. For the last address 2u, the mask is (2u)&(X−1−u)=(2u)&(2^j−1), which vanishes because 2u is divisible by 2^(j+1). All temporal bounds hold, and the lag is X−u=2^j. Thus the final column has precisely one crossing at each lag 1,2,4,…,X, not just the claimed total. The first column s=0 has u=e=0 and one crossing. Direct enumeration at m=1,…,8 matches both counts.

One can also see the local-address failure at width two: the three width-one bit triples (s,u,e) are 000,100,110, but reading 110 then 100 from least significant upward fails the live check. The count comparison above is stronger: it rules out fixed one-bit monomer marks even if u and e are re-encoded nonlocally. A successful tiling dictionary should carry state in its column mark, or encode the physical column through a different statistic. This concerns the fixed Rule 126 control, not the Rule 30 center.
