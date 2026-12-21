# Sharp five-symbol exit fibers under the mod-3 wheel

For a fixed nonzero mod-3 starting residue, positive half-gaps from 1 through 5, and n=t+1>=4 gaps, the largest fiber with fixed span and fixed full left exit list has size exactly 3*2^(t−3). For start 1 it is attained only by register (2,1,...,1), at either of the two spans 3t and 3t+2. Start 2 is its reflected version. This closes the 4/3 constant-factor gap in [Riemann's wheel-three estimate](https://github.com/eliottcassidy2000/math/blob/c02cb195fe53fdde2c8c3c190a16df15c6603422/research/riemann-gilbreath-five-symbol-wheel3-exit-fibers.md).

The left register fixes the first gap and the parity of every later gap (the Pascal matrix is triangular with unit diagonal). Each odd gap is either a hold or a switch on the two allowed residues, with exactly one label of each kind. A legal even gap is a forced switch. A pinned span fixes the final residue. Therefore after any fixed prefix with o odd slots remaining, the completion count is at most 2^(o−1) if o>0, and at most one otherwise.

Start at residue 1; reflection x->6−x and start residue 2 exchange the two cases. If any free gap is even, the preceding bound is at most 2^(t−2) (or one if all free gaps are even). Suppose all free gaps are odd. An odd first gap can only be 3 or 5. After 3 the next candidates are 3 and 5, and after 5 the next candidates are 1 and 3. Their distances to the first gap are distinct, so the second exit fixes that gap. This again leaves at most 2^(t−2) completions.

The only legal even first gap is 2. Its second gap can be 1 or 3, and either gives second exit 1. Here are the only legal prefixes for the next two slots, with the third exit:
   
    (second,third) = (1,3), (1,5), (3,1), (3,3)
    third exit                  1      3      1      1

A common third exit allows at most three of the four prefixes. Each has exactly 2^(t−3) wheel-legal completions to either prescribed residue. To attain equality all three prefixes of third exit 1 must be retained, together with every completion for the prescribed residue. Those are precisely the paths that have a 3 in their first two free slots with no preceding 5. By the anchored-language result they all have the same left register (2,1,...,1). Alternating switches 1,5 with holds 3 give the spans 3t and 3t+2 according to final residue. This proves sharpness and uniqueness. The witness concerns residues and a span, not primality or adjacency.
