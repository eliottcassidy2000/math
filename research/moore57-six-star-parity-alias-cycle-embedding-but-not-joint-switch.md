# Cycle marks allow six stars, but girth forbids their jointly legal switches

The [six-star parity-only triple](https://github.com/eliottcassidy2000/math/blob/906adda8cce3639d094a12a06e32709c2b878cf9/research/moore57-pooled-switch-triples-triangle-and-six-stars.md) shares one packet pair on one shore and uses a matching of the six K₆ stars on the other. There are two different questions. **Every allowed 45-anchor cycle census permits an embedding of the six star blocks** satisfying all their pairwise distance-one and distance-two exclusions. But **at most one of the three switches can be legal on a single Moore cross-packet graph**, even with no cycle lengths supplied. Neither statement constructs a full equality layout.

## Every cycle census permits the local block embedding

In a cycle of length ℓ≥5 place floor(ℓ/5) runs with three marked slots followed by two blank slots, leaving any remainder blank. Slots in different runs are separated by cyclic distance at least three. On a 45-site sign shore there are at least five runs: floor(ℓ/5)≥ℓ/9 for every ℓ≥5, and the lengths sum to 45.

Write the vertices of K₆ as ∞ and the elements of Z/5. Its five perfect matchings, indexed by a∈Z/5, have edges {∞,a}, {a+1,a−1}, {a+2,a−2}. Assign the fifteen K₆ edge labels to the three slots in each of five runs, using one perfect matching per run. Each star then selects five labels, one in each run. No two labels of a star are within cycle distance one or two, exactly the cycle constraint on a five-block. Different stars share exactly one label. This is a local block embedding only: it leaves all other packet blocks and all remaining common-neighbor tests unsupplied.

## Why the formal parity triple is not jointly legal

Every two stars share an anchor. Any packet on the other sign can be adjacent to at most one of the six star packets. Two such cross neighbors would make a four-cycle through their common anchor. In particular the shared two packets in the parity-only triple see at most two cross edges into the entire six-star bank.

A legal binary rectangle flip requires two existing diagonal edges: one from each of the two shared packets, into different endpoints of its opposite pair. The three opposite pairs are disjoint. Two legal switches would require each shared packet to have two distinct star neighbors, which is impossible. Even after one such flip, the only star contacts of those two packets remain inside the flipped opposite pair; neither other disjoint opposite pair can become legal just by performing that flip. Thus the parity-only triple is a genuine algebraic readout alias, but cannot arise as three jointly available rectangle flips in one completion. This conclusion does not use adjacency of the shared pair itself.

The separation mirrors the [octavic conductor shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/absolute-shtuka/conductor-shadow-versus-subfield.md): a valid small configuration need not lift to the stronger compatibility test. The 1-factor moves also complement the [affine-plane matching read](https://github.com/eliottcassidy2000/math/blob/648fbf2be1dae283d393b42440847dc74d18f931/research/moore57-affine-plane-packet-overlaps-permutation-22-reads.md), where legal local overlap improves readout rather than preventing a switch.
