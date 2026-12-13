# Count exact blue and black fibers of a complete cut barcode

Use the [span filtration](README.md) on a marked Hamilton path and give its two endpoints ordered birth profiles U,V on the n−1 cuts. This note counts all compatible lines and their blue/black split in polynomial time, not just their first shell. It also certifies an impossible profile pair by producing count zero.

For a fixed span s, write x_i for the backward bit on (i,i+s), i=1,…,n−s. The pins of that span crossing cut j have consecutive index interval
`[max(1,j−s+1), min(j,n−s)]`.
If U_j=s we require a 1 somewhere in that interval; if U_j>s we forbid every 1 there. If U_j<s this span has no obligation for U. Do the same for V and bit 0. These conditions are necessary and sufficient, since each birth is precisely the minimum among crossing spans of the appropriate color. Distinct spans use disjoint pin sets, so their counts multiply.

For blue, impose the reflection equation x_i=x_(n−s+1−i) in each span. Folding i onto min(i,n−s+1−i) sends every consecutive interval to a consecutive interval: it moves by one on either side of the center, and may repeat at the center. Each presence or absence condition therefore remains one interval condition on the half-word. This yields the exact blue count by the very same algorithm. The black count is total minus blue.

## Release constraints when their interval ends

Scan a span word or folded word left to right. Keep the last positions of 0 and of 1, using zero as a sentinel. When position r is filled, release every constraint ending there. A required occurrence of b in [l,r] is exactly last_b≥l; a prohibited occurrence is exactly last_b<l. All constraints at one endpoint reduce to a pair of lower and upper bounds. Each step branches over a bit and discards a state failing these bounds. At time r one last occurrence is r, so the number of possible states is O(r). Thus the total cost is O(n³) arithmetic operations and O(n) live states, processing the spans sequentially (counts themselves can have O(n²) bits).

For n≥3, U≠V since the first cut's unique crossing span-two pin collapses it at exactly one endpoint at scale two. The ordered count for a specified (U,V) therefore equals the number of undirected lines for the unordered pair {U,V}: the profile order picks exactly one of the two orientations. Counts are with the marked spine still in place, not quotienting different path charts at a merged isomorphism node.

[Replay](barcode-replay.js) verifies both counts independently by enumerating all tilings at orders 3 through 7 and comparing each realized pair's exact blue and total counts.
