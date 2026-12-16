# The one-bit report as a geodesic, and fixed erasure costs

This strengthens the [pair-core and fixed certificates](https://github.com/eliottcassidy2000/math/blob/c1a29c69dd858ebf37fc9ee6f75ff5a04c7409d6/research/ramanujan-gilbreath-fixed-flag-pair-cores.md) for the four frozen shift-15 CRT completions. It does not change actual bucket losses, infer primality, or address the full Gilbreath conjecture.

## A certificate that survives feedback

For two viable worlds u,v after a first report y, give each its own remaining lie budget s_u,s_v. A second batch must separate a conflicting pair in at least s_u+s_v+1 positions, since two unequal-radius Hamming balls intersect exactly when their centers have distance at most the sum of their radii. Thus the ordinary weighted pair certificate survives on any report that lies along a Hamming geodesic for each selected pair and keeps both endpoints viable. Every initially asked differing flag costs a total of one lie; every equal flag answered correctly costs zero. Consequently, for each such pair the original demand of five discrepancies applies to the union of the used flags.

For both 561 profiles, use the complete report z={3} (prime 3 lost, all other flags intact). It lies simultaneously on geodesics for the following triples of edges, in decimal killed-class mask notation:

- Profile A: (7,14), (12,3), (14,5). Eleven physical flags cover at most 14 of the required 15 weighted hits.
- Profile B: (12,3), (13,3), (14,5). Ten physical flags cover at most 14 of the required 15 weighted hits.

At most two first-batch reads cannot eliminate any world, so the z branch needs total 12 in A and 11 in B. In fact **any** adaptive strategy beating the corresponding fixed optimum must, on the z branch, expose a third discrepancy of at least one endpoint before stopping. This is a small proof of the first-two-read plateau from the [published two-round frontier](https://github.com/eliottcassidy2000/math/blob/476dfa12e2373ecd7c172fb4a274d9635e0fd790/research/gilbreath-shift-fifteen-two-round-flag-frontier.md). It also explains why the [full-transcript three-lie obstruction](https://github.com/eliottcassidy2000/math/blob/9688e12c968d256ca12b07fc14d8dfade411be0a/research/gilbreath-shift-fifteen-three-false-flags-end-recourse.md) and a two-lie lower certificate can use exactly the same received word.

## Located erasures

With t false flags and e located missing reports, the fixed pair demand becomes 2t+e+1: erase up to e of the differing positions before splitting the remaining discrepancies. In the graph model this is sufficient by the same pair-core argument and holds regardless of which flags are erased.

All eleven profiles have a conflicting pair at full distance six. Thus two erasures and two lies break even complete reporting, witnessed by one pair in every profile. With one erasure and two lies, the fixed depths in previously published order are **15, 12, 12, 9, 12, 14, 12, 8, 9, 12, 11**; the respective numbers of minimal named stock menus are **10, 1, 10, 1, 10, 6, 1, 6, 1, 10, 6**. This counts required distinct readable slots, not all ways of assigning prime names to the stock. The best profile's six choices consist of *all six* labels of the shorter difference set and a two-subset of the four labels of the longer set outside the shorter. This complements the [one-erasure results](https://github.com/eliottcassidy2000/math/blob/665576110c0afdb183f50e2073a28238431c183c/research/gilbreath-shift-fifteen-false-flags-and-located-report-erasures.md) without a second search over transcripts.

To check the census, use the rows of the pair-core replay. For each profile obtain its conflict differences D the same way; change the fixed acceptance line to `D.every(d=>Q.filter(q=>d.includes(q)).length>=6)`, keeping the least successful cardinality and counting its menus. The weighted 14-hit bound and the edge triples for the first-batch claim are already certified by that replay.
