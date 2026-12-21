# The 297-state bit is a certificate, not a worst-case compression guarantee

Use [the exact marked 2909-wheel window and replay](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js), ranks [967754,968226]. For each indicated extra indexed bit, retain all candidates with the observed value at that rank, rather than inserting a singleton anchor unless the bit actually implies it. Recompute the forward candidate graph, trim unsuccessful suffixes, and fold using bidirectional mode 2 until singleton. Zero-based bit index (bit 2 is the mod-8 bit).

| Rank | Bit | Answer 0: peak, coalescence | Answer 1: peak, coalescence |
|---:|---:|---:|---:|
|968185|2|297,83|2359,139|
|968197|3|2351,139|567,80|
|968197|6|2351,139|567,80|
|968190|6|2359,112|631,139|

In particular, at rank 968185 the candidates are 14,957,573; 14,957,581=3433×4357; 14,957,633; and 14,957,653. The true bit selects the third. Its opposite permits the other three and preserves the entire old measured peak. Thus the strong 297-state bound is an arithmetic observation about the actual tape, not a uniform guarantee on both possible answers. Rank 968197 offers a different trade: its favorable answer is faster to coalesce but wider, and the opposite answer trims only eight states. No optimality among all possible indexed or joint bits is claimed.

To reproduce, modify the candidate-edge loop of the linked replay to reject y when its rank is the measured rank and its bit disagrees. Before reducing, pass backward from the endpoint and remove edges whose target cannot reach it. This leaves the exact nonempty branch language. Use the same singleton test and mode 2 for both bit values.
