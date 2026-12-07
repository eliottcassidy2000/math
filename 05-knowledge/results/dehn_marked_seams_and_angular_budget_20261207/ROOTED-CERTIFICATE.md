# Rooted certificate, sharpness, and the six-step Eisenstein clock

Companion to [the seam and gap proof](README.md).

## Degree bound for marked paths and covers

The bounded-cover edit bound has a direct extension: a spanning directed path, or a spanning directed path forest in specified ordered slots, uses at most two arcs incident with each cover vertex. The product of arc literals for each configuration has degree at most 2r. Any named endpoint in the cover saves one in this bound, and a vertex required to be a singleton saves two. This works for separate endpoint coordinates, arbitrary fixed readers, and joint polynomial identities checked coordinate by coordinate. At one apex the apex-start and apex-end vectors' corresponding scalar entries are affine; unrooted H is quadratic. For disjoint Boolean bundles, empty/singleton/pair differences therefore certify simultaneous scalar additivity and preservation of both specified apex endpoints for every combination on that board. It does not certify a new unspecified reader.

The degree bound 2r is sharp. Take an ordered join of r directed triangles. In each triangle fix the return arc and allow the other two arcs to flip, with bits x_i and y_i. A component contributes 1+2(1-x_i)(1-y_i); the ordered join multiplies these factors. The full-degree coefficient is 2^r, and the editable arcs have a vertex cover of size r. Thus a general check that discards the highest permitted interaction order cannot work.

## Physical +2/+2 square and its scope

On vertices 0,...,5 take the fixed remainder with outgoing masks [18,0,3,7,14,31], then add apex 6. Use outgoing mask 6 for the apex and permit disjoint toggles of masks 8 and 21. One obtains

    apex mask    H   H starting at apex   H ending at apex
        6        9           0                    0
       14       11           0                    0
       19       11           0                    0
       27       13           0                    0

The exact cut formula and the two rooted sums in the main note verify the square. Independently, the ordinary subset endpoint recurrence counts these four boards. This is a physical additive square attaining 9, 11, 13; it is not an endpoint-ready positive seed at the apex, nor is it a multiplicative generator of prime heights. The weighted pairing is the correct next test for additional edits, not scalar equality of the two middle states.

## The old cubic phase has a literal clock

Let I_T(t) count disjoint odd-cycle packings by number of cycles and let omega be a primitive cubic root. Appending a directed triangle by ordered join multiplies I_T(t) by 1+t. At t=2 this is the growth H -> 3H. At t=omega it is multiplication by 1+omega=-omega^2, a primitive sixth root of unity. Thus any nonzero Eisenstein readout returns after precisely six ordered triangle joins, while height grows by 3^6. The norm is constant all along. For the inherited H=29 exchange, t(t-2) becomes -1-3omega; it never vanishes along this clock, so the arithmetic observer continues to separate the two pieces despite identical heights. This is an honest second clock on the same physical ordered-join operation. It neither transports actual dihedral angles nor selects a prescribed prime, and does not tell us whether an open seam remains ready.
