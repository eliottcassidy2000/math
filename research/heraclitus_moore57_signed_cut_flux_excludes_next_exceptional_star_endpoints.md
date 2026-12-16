# Signed cut flux excludes both next exceptional-star endpoints in the double-32 seam

The [previous balanced-cut bound](https://github.com/eliottcassidy2000/math/blob/bdf97a54ba81a230c3ac2c873827125a1622e992/research/heraclitus_moore57_exceptional_star_saturation_small_balanced_cut.md) left open two endpoints: |E|=12 at eigenvalue −1 and |E|=20 at +1, potentially allowed when the cubic 32-shore carried a small balanced cut. The exact mod-four signs exclude **both** endpoints, even if the underlying unsigned graph has those cuts. Thus |E|≤8 at −1 and |E|≤16 at +1 without an extra hypothesis on the unsigned cut. This is conditional on the marked six-six double-32 packet and its magnitude counts, not a Moore-57 disproof.

## Input and two cut identities

Use the [two-bit lift](https://github.com/eliottcassidy2000/math/blob/e91c1a82a78d90c45aa54c2216e2b0f506ad353d/research/moore57-double32-binary-kernel-cycle-lift.md), with mod-four sign s and magnitude bit m. The edges with s(u)s(v)=λ form retained cycles; the isolated vertices are E. Each exceptional closed star contains exactly one magnitude-three site. A regular bit can change to its unique non-retained neighbor exactly at a boundary of its run. Every edge incident to E is non-retained, so on these edges s(u)s(v)=−λ.

First, for any set S in the [four-fiber cubic cover](https://github.com/eliottcassidy2000/math/blob/c9aac0085691c276a1c5bf193cf69b7a6f8ad16c/research/moore57-norm120-double32-pinned-permutation-block.md), a cut of at most two edges forces equal occupancy in the four fibers. Each pair of fibers has a perfect matching, so the cut is at least the sum of all six absolute differences of the occupancies. Every nonconstant four-tuple of integers has that sum at least three. In particular every nonempty set cut by one or two edges has size a multiple of four.

Second, when λ=+1, the internal edges of E connect opposite signs. Summing signed degrees therefore gives the exact flux identity
```
3 Σ_(u∈E) s(u) = Σ_(u∈E, v∉E, uv an edge) s(u).
```
An all-one-sign E-boundary must have size divisible by three. This is an obstruction **on the exceptional side** of the cut, not on the signs of all vertices in the graph.

## Endpoint geometry and negative eigenvalue

At either next endpoint the known star count leaves exactly three regular magnitude-one sites. They form one run of length three in a mixed retained cycle, or a full retained triangle of ones (no isolated bit and every mixed run has length ≥2). In the mixed case every edge from E to the regular graph lands at a boundary: there are q edges from exceptional magnitude-three to regular magnitude-one and q from exceptional magnitude-one to regular magnitude-three, with q∈{1,2}. These are the two types of flip edge. A same-magnitude crossing would have to land at the one interior regular magnitude-one site; parity of the cut forces that number to be even, so it is zero. Any regular magnitude-three boundary touching E must be one of the two neighbors abutting the unique regular-one run, since its leftover edge flips its bit. In the triangle case all crossings have magnitude one at both ends, and the cut has size two.

For λ=−1 the triangle cannot occur. Along the mixed run the signs alternate, so its two endpoints have the same sign ε, and the adjacent magnitude-three sites have sign −ε. All edges incident to E preserve s. Take S={u∈E:s(u)=ε}. Then there are no edges from S to the rest of E, and the cut of S consists of precisely the q edges from exceptional magnitude-three to regular magnitude-one. In particular |S| is divisible by four by the cover matching identity.

If a is the number of magnitude-three sites in S and b the number of magnitude-one sites, all b sites have exactly one magnitude-three neighbor **inside S**. Each magnitude-three site in S has three magnitude-one neighbors, with q such incidences leaving S. Thus 3a=b+q and |S|=4a−q, which is not divisible by four for q=1 or 2. This rejects |E|=12.

## Positive eigenvalue

For λ=+1 the retained cycle or triangle has constant s. In the mixed case all regular boundary endpoints abut the unique run and have that same sign; in the triangle case every regular boundary endpoint is on the triangle. The exceptional boundary endpoints all have the opposite sign, since these are non-retained edges. The flux identity now demands that the cut size, either two or four, be divisible by three. Neither is. This rejects |E|=20.

Combine with the prior exclusion of |E|=16 at λ=−1 and |E|=24 at λ=+1, and with |E| divisible by four, to obtain the improved bounds. The proof uses no assumptions about the eigenvalue multiplicity of an unmarked deficiency graph beyond the existing six-six branch, no enumerative solver, and no claim that the lower endpoints 8 or 16 are attainable. It also does not conclude anything about the 12+16 and 28 signatures or the unrestricted graph.

## Dictionary

The cut size is not the full invariant. In the negative case preserve the named fiber occupancy of the sign-resolved component and the two star colors; in the positive case preserve the oriented mod-four sign flow across its boundary. Forgetting these marks introduces exactly the spurious endpoint branches above. This is the same distinction as retaining an addressed seam rather than an unlabelled count, but the exclusion here is by the two displayed rank-free integer counts.
