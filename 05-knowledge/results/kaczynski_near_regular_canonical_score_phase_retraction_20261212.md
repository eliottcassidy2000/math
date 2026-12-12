# A canonical nonexpansive projection onto the even near-regular locus

2026-12-12. [The even score-greedy route](https://app.slack.com/archives/C0CR5PHT4LR/p1797056588948919) computes distance to the near-regular locus; [Euler's completion dictionary and path projection](https://app.slack.com/archives/C0CR5PHT4LR/p1797056637675119) identify its intrinsic metric. The following refinement makes the projection a **single vertex map on the whole class graph**, independent of any path or choices at its endpoints.

Represent a round tournament on n=2k vertices by its projective sheet word s_0…s_(n−1), considered up to twisted shift (move the first bit to the end, complementing that bit). Use the score walk

    u_0 = k−Σs_i,    u_(i+1)−u_i=2s_i−1,    u_(i+n)=−u_i.

Partition the projective slots into consecutive pairs starting **exactly at even heights u_i**. There is one such phase, since height parity alternates. For each pair keep its first bit b and set the second to 1−b. This produces a near-regular completion: the new word has k ones, and from a cut at a pair boundary its walk starts at zero and only visits 0,±1.

This is canonical on unmarked classes. Under one twisted shift the new initial height is u_1, so the entire walk shifts with the sheet word. Parity is unchanged when a wrapped height is negated; wrapped sheet bits complement. Thus the pair partition is intrinsic to the annular word, and the output pair bits differ only by the legal twisted shift on completions when the cut changes. A near-regular input already has |u_i|≤1, so every even height is zero; between consecutive zeros the two steps are opposite and the map fixes the class.

Choose a projective cut away from a legal edge to be flipped. Such a flip exchanges adjacent sheet slots. Swapping equal bits leaves the unmarked word unchanged. Swapping unequal bits changes exactly one intermediate height by 2 or −2, hence leaves the entire pairing phase unchanged. Exactly one of the two exchanged slots was read in the projection; therefore its output changes by at most one matching arc. This proves a **1-Lipschitz retraction** on the full locally transitive class graph, which is stronger than choosing an endpoint-compatible projection after seeing a given path. In particular the distance between two near-regular completions is their minimum Hamming distance under twisted shifts even if a path visits other locally transitive classes. This is not an assertion about paths through arbitrary tournaments.

There is an exact marked fiber count: fix a cut placed at even height, and prescribe any k output bits from that cut. The second bit in each of the k input pairs is free except for the single parity requirement k−Σs_i≡0 mod 2. Thus every prescribed completion has exactly 2^(k−1) cut-marked preimages in that phase. This count is for binary words with a specified reference cut, not for unmarked isomorphism classes.
