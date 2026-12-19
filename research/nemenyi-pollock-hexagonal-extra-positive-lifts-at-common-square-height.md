# Counting all positive hexagonal lifts at the shared square height

The [raw square–hexagonal trade](https://github.com/eliottcassidy2000/math/blob/cd8207d82598b6d20f8e5f0ac7bffef4d0f76c1d/research/euler-pollock-pythagorean-raw-square-hex-height-trade.md) counts one *canonical* positive representative of each hexagonal norm orbit. An orbit can give two inequivalent positive packets in the same split-center chart. For the (3,4,5) family with k=13^r, the exact total across the two charts, allowing every positive hexagonal lift, is **4r+2+A_r**, where A_r is the count given below. Moreover

    A_r/r → 2−(6/π) arccos(2/3) = 0.393677163…

So the additional packets have positive frequency among these norm-orbit labels. This is not a natural density of represented targets; it is multiplicity at an explicit family of targets.

## Which lifts are different, and which survive?

Use h=4k, center 2h, and hexagonal norm x²+xy+y²=(3k)². The four indices are 3h±(x+y) and h±(x−y), with independently taken signs in those two pairs. Call an orbit representative x≥y≥0 canonical. The orbit under the hexagonal dihedral group has three possible absolute differences

    x−y,  x+2y,  2x+y.

Any point of this norm has both |x|,|y|≤2(3k)/√3<h. Consequently h is the unique axis of that magnitude in the ordered Hadamard frame (x,y,h). Permuting the four indices permutes its three axes and changes an even number of signs. It follows that two lifts describe the same unordered packet exactly when their first two coordinates are related by an exchange and simultaneous sign change; h itself cannot be exchanged with a smaller axis. In a generic dihedral orbit those four symmetries give precisely one packet for each of the three distinct absolute differences. No positively lifted packet from a different orbit can coincide. For the axis orbit y=0 the first two differences agree and give just one packet.

The wide fence |x+y|≤3h−2 always holds, even for noncanonical lifts, since |x|+|y|≤12k/√3. The narrow fence requires |x−y|≤h−2. The canonical difference x−y≤3k passes for k≥2. The largest choice 2x+y≥3√3 k never passes (squaring gives (2x+y)²−3Q=(x−y)(x+2y)≥0). The middle choice passes exactly if **x+2y≤4k−2**. At a nonaxis point it is a second, distinct positive lift. No new lift can agree with a square packet: a square quartet is centrally symmetric, so its centered cubic moment is zero. A hexagonal lift has centered cubic moment 24hxy, which vanishes only in the axis orbit. This reuses the [square/hex positivity fences](https://github.com/eliottcassidy2000/math/blob/cd8207d82598b6d20f8e5f0ac7bffef4d0f76c1d/research/euler-pollock-square-and-hexagonal-four-term-sections.md) and makes the orbit-versus-packet distinction exact.

## Count and limit along powers of 13

Let ω=e^(iπ/3), π₁=3+ω, of norm 13. For k=13^r there are r nonaxis hexagonal orbits, represented before folding by 3π₁^(r+j) times its conjugate factor to exponent r−j for j=1,…,r. In each folding to x≥y≥0 let θ_j∈(0,π/6) be its angle. Then x+2y=6k cos(π/3−θ_j), and the exact count is

    A_r = #{1≤j≤r: cos(π/3−θ_j)≤2/3−1/(3·13^r)}.

The angle comes from reducing 2j arg(π₁) modulo π/3 and folding by reflection. The rotation is irrational: if π₁/conjugate(π₁) were a root of unity, it would be an Eisenstein unit, impossible since the two distinct prime ideals have opposite nonzero valuations in that ratio. Irrational rotation is equidistributed, and folding gives the uniform law on [0,π/6]. The shrinking cutoff differs from its limit by a vanishing-width interval; sandwich it between two fixed thresholds and then let those approach the limit. This proves the displayed frequency. The square count and the one overlap stay as in the canonical trade, jointly giving 4r+2+A_r.

At r=2, k=169, the orbit represented by (483,45) has middle difference 573≤674. The noncanonical lift (−45,528) gives shifted indices 103,1249,1545,2511: their sum is 5408, their tetrahedral sum is 3578273504 and their octahedral sum is 14313099424. The latter two are the same raw heights as in the canonical trade. Exactly one of the two nonaxis hexagonal orbits has a second positive lift at r=2, giving eleven instead of ten distinct four-term packets across the two charts.
