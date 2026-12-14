# Four nine-cut orbits one step below the Fermat error ceiling

**Local 274177 bank only.** Retain the twelve marked raw slots and allow 68,359 wrong replies, with no additional erasure. The unresolved optimum is nine or ten nonzero omissions (slot zero is free). A *light* omission is a physical slot cutting 18 of the 64 critical lag-14 pairs, the smallest nonzero cut weight.

**Result.** Exactly **256** feasible nine-omission banks use only light slots. They form four 64-element rotation orbits and two reflection-paired dihedral orbits. No such bank can be extended by **any** tenth slot, even if it is heavier. Consequently a hypothetical ten-omission solution must contain **at least two and at most six heavier cuts**. This does not exclude ten in general. In the graph on these 256 light banks, replacing at most four slots never moves to another bank; allowing five replacements makes the graph connected with diameter **six**. This exchange claim is restricted to the all-light nine-omission layer.

## Relation to the prior ceiling

At this error budget the required distance is 136719. The full physical table has distance 136722 on lag 14 and at least 136758 on every other pair, by the [one-below-ceiling replay](https://github.com/eliottcassidy2000/math/blob/5c4959de63da2c544e25e5457609c1dd57aca2e8/research/fermat_phase_one_below_physical_error_ceiling_20261214.md). Thus up to ten nonzero omissions are feasible if and only if their named lag-14 edge loads are at most three; retaining or omitting zero does not change distances. All these lag-14 pairs cross quotient classes, so the test is identical for all phases or quotient recovery at these sizes.

[The capacity-two full census](https://github.com/eliottcassidy2000/math/blob/14ae7505dd18f281738f9b15e453d5418a9865e5/research/fermat_phase_capacity_two_all_optimal_64_banks_20261214.md) covers one flagged erasure in addition to the errors. Our layer has capacity **three**, so it is not that 64-cycle. [Lagrange already excluded ten light cuts and dihedrally invariant ten-packs](https://github.com/eliottcassidy2000/math/blob/ef2bc8065e6d35c17a33d782ce096531c4a86553/research/fermat_local_omission_asymmetry_and_full_orbit_endpoints_20261214.md). This census excludes the next mixed-weight layer as well.

## Two rooted searches suffice

The 128 light physical slots are two orbits of multiplication by 1024, which shifts phase by five, with representatives 166862 and 175224. Rotate any nonempty light bank to include one of these anchors. Build the bank in order, keeping the three bit masks of edges used at least once, twice, and three times. A new cut C is legal exactly if it misses the last mask. The updated last mask is its old value OR the intersection of C with the old twice mask; the other two masks update in the same way. Thus no anonymous load total is used as a substitute for this named-edge feasibility check.

The 64 critical edges split into two 32-cycles. Every light cut spends either (12,6) or (6,12) on the two cycles. In a partial pack let h₀,h₁ be the loads already spent and r the number of light cuts still needed. If a of those r spend the (12,6) profile, the final loads are h₀+6r+6a and h₁+12r−6a. Each must be at most 96. Intersect the resulting interval for a with the counts of the two profiles still available. A failed interval proves no completion; a surviving interval is not itself a completion.

There are 18 anchored completions at each anchor. Rotating and deduplicating gives four orbits of length 64, each with unordered cycle-load pair {78,84}. Reflection pairs the four orbits two by two. Representative omitted sets are:

    1028 13869 49262 54940 65085 65792 117955 205697 269897
    1028 13869 54940 81613 88116 117955 221904 257057 260340
    1028 4112 22029 49262 65077 65085 212363 229476 269897
    1028 11009 44701 61814 65085 155884 211140 221904 273107

The replay checks that none of their rotations hits any marked slot. It forms the exchange graph explicitly from named slot intersections; five replacements are the first radius with any edges, and it is already connected at that radius. Its diameter there is six; at radii six, seven, eight, and nine the diameters are five, three, two, and one, respectively.

## No tenth cut after a nine-light pack

Each anchored completion has already spent 162 units of the total capacity 192. The tenth cut therefore has even weight at most 30. Every possible tenth cut must avoid the saturated mask of its nine-light subpack. The replay tests **all** raw cuts of weights 20 through 30 against those named masks: 2,012,544 checks per anchor, none legal. This is a deliberately relaxed scan that permits a marked slot as a candidate; excluding marked slots can only reduce the set. The weight-18 case was already excluded by the all-light ten-pack proof cited above. Therefore a ten-pack would need at least two heavier cuts. Since each heavier cut costs at least two units above 18 and ten light weights already total 180, it can have at most six heavier cuts.

[Exact census, saturation scan and exchange replay](https://github.com/eliottcassidy2000/math/blob/9748bd01bae4211a23032c01a63a8a0ac1522ddc/research/fermat_phase_cap_three_nine_light_census_20261214.cjs). The role of the two cycle margins is a prune; the actual classification and disjointness use literal physical slots, not only cut weights or rotation-averaged occupancies. This is phase recovery, not a primality test.
