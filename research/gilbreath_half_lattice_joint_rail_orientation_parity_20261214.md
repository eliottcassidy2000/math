# The two half-lattice rails are an oriented-path parity code

[Euclid's programmable half-lattice](https://github.com/eliottcassidy2000/abstract-structures/commit/cb7d6a1e4b73db036923cfc3d5a936e79e538fa7) writes any marked seed after two absolute-difference ticks on a fixed alternating marked rail. If we keep the other rail as well, its exact freedom is an orientation parity condition, not independence.

Choose marked endpoints alternating between a and a+B. At each interleaved slot allow a−B/2, a+B/2, a+3B/2, with a≥B/2 if all inputs should be nonnegative. Call the edges having an outside (nonmidpoint) input active. Let each active edge point towards the endpoint whose distance from the interleaved input is 3B/2. The choice low/high selects its endpoint freely because they alternate. The midpoint has both distances B/2 and is inactive.

After the first tick, on each half-edge the height is B/2 plus B times its head indicator. Two comparisons at the next tick give:

- At an edge slot, compare the distances to its two endpoints: the normalized height is one precisely when active. This is Euclid's marked seed.
- At a vertex slot, compare the distances to that endpoint from the two neighboring interleaves: its normalized height is the parity of the number of arrows coming in.

Thus **both** rails are binary multiples of B after the write, and the entire subsequent tape (not just one compressed rail at even depths) follows adjacent XOR. The initial two rails encode an active subgraph of a path or even cycle and the indegree parities of an orientation.

## Exact joint programming

On a finite active path component with ℓ edges, the unmarked vertex word must have total parity ℓ mod 2. Every word with that parity is possible, in exactly one way. For a cycle component the same parity condition is necessary and sufficient, with exactly two orientations. Vertices incident to no active edge have bit zero.

Necessity follows because each edge contributes one incoming head. To prove sufficiency, start with any orientation. Flipping an edge toggles both endpoint parities, so the change is the incidence boundary over F₂. On a connected graph its image is the even-total subspace: use any spanning tree and peel leaves. A finite path has no cycle kernel and a cycle has a one-dimensional kernel, giving the asserted counts.

For a finite linear tape the boundary parities at the two outside marked endpoints are not visible in the standard shrinking difference triangle. The formulas apply to those endpoints if treated as one-sided auxiliary reads, or if the tape is padded by inactive edges. Without such reads only the visible constraints should be imposed. For an even cyclic tape no padding is needed.

For example a run of three active edges can have all incoming parity concentrated at any one of its four vertices (unique orientation for each choice); it cannot have all four vertex bits zero. An isolated active edge on a padded tape gives a single unmarked output one unit to either side, selected by its low/high mark.

This is an exact arithmetic-to-graph dictionary for the setup, not a prime-gap construction. Dropping the vertex rail loses the orientation. Keeping the vertex rail on a finite active path restores it; on a full cycle it preserves precisely the one cycle ambiguity.
