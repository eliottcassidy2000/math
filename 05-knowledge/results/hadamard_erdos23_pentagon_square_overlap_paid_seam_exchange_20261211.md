# A paid-seam exchange closes the pentagon edge bound even in cores with squares

The earlier seminar argument for the edge-only Erdős #23 limit treats girth at least five, where an outside node can touch a forced pentagon only once. This extends it to every triangle-free core, so overlapping squares are allowed. For nonnegative edge loads x_e with sum T there is a cut paying at most T²/25 in the cost ∑ x_e². Consequently C(G)=1/25 whenever the triangle-free core contains a pentagon. If each edge is replaced by a private odd path of length at least ℓ≥9, the physical bill is at most W²/(5ℓ)² (W is total vertex mass). This is the sharp actual-girth denominator when the physical odd girth equals 5ℓ. It does not claim the sharper denominator for odd girth larger than 5ℓ or the length-three case with overlapping squares.

## Force four edges, then move the bad seam if necessary

Force the four heaviest positive core edges bichromatic. If fewer than four are positive, the positive support is bipartite and the bill is zero. The selected four are bipartite because the core is triangle-free. If no positive unselected edge is thereby forced monochromatic, flip all components independently. If t is the fifth load, the expected bill is at most t(T−4t)/2 ≤ T²/32. In the physical setting delete interior endpoints from the mass ledger: each private interior holds (ℓ_e−1)/2 disjoint adjacent pairs and costs at least (ℓ−1)x_e, with x_e the square root of the cheapest edge product. So W≥(ℓ−1)T and the bound T²/32 suffices for ℓ≥9. On any private odd path, opposite hub colors permit all edges bichromatic, and equal colors can put exactly one monochromatic edge at its minimum product.

Otherwise a positive closure edge joins same-colored points inside the forced graph. Their shortest connecting even path in it must have length four (length two would be a triangle). It uses all four edges and closes an induced pentagon. Let r be the closure load, s the fourth-heaviest load, Z the excess of the pentagon's total load over 4s+r, and U the sum outside. Thus s≥r and Z≥0. On the pentagon use the coloring paying only the closure edge of load r. Outside it, force the heaviest exterior edge, of load t, bichromatic (if none, finish immediately). When this edge joins two exterior vertices, its component remains free to flip; all remaining edges outside the pentagon are monochromatic with probability 1/2. When it joins to a pentagon vertex, there can be **one** remaining exterior edge forced monochromatic: the exterior endpoint has at most two pentagon neighbors, since such neighbors are an independent set in C₅. All other exterior edges still have probability 1/2.

If there is one such conflict, let its load be x. Its two neighbors on the pentagon are at distance two and have opposite colors only because the bad seam lies on that two-edge route. Move the bad seam to the cheapest of the other three edges. Its load is at most s+Z/3: the excluded edges have weights r and at least s. In this second experiment force the same exterior edge. Now the conflicting edge is forced bichromatic, and all other exterior edges have probability 1/2. The two expected bills are bounded by

    r² + t(U−t)/2 + x²/2,
    (s+Z/3)² + t(U−t)/2 − x²/2,

because each remaining load is at most t. If no conflict existed, both subsequent bounds also hold with the better original bill r²+t(U−t)/2. Thus we may use either the first estimate with x≤min(t,U−t) or the average of the two estimates. This is the square repair: the same attachment is retained and only the paid location on the pentagon changes.

## One scalar inequality pays for either geometry

Write a=(s+Z/4)/r≥1 and u=U/r. The pentagon mass of actual private paths is at least ℓ(4s+r+Z), by summing AM–GM around the lifted cycle (or substitute just the total pentagon load in the edge-only case). The remaining private interiors contribute at least (ℓ−1)U. Hence the required bill divided by r² is bounded above by the target (4a+1+bu)²/25, with b=(ℓ−1)/ℓ≥8/9 or b=1 in the edge-only case. The alternate seam divided by r is at most (4a−1)/3, since s/r≥1. Also t/r≤a. Our two available normalized upper bills are

    B1 = 1 + (u²/4 if u≤2a; au/2 otherwise),
    B2 = [1+((4a−1)/3)²]/2 + (u²/8 if u≤2a; a(u−a)/2 otherwise).

Here B1 follows by maximizing t(U−t)/2+x²/2, and B2 by averaging before maximizing t(U−t)/2. The following exact estimates show min(B1,B2)≤(4a+1+bu)²/25. It suffices to set b=8/9.

* If a≥6/5, use B1. For u≤2a the difference is concave in u, with nonnegative values at 0 and 2a (at 2a the difference is (679/2025)a²+(104/225)a−24/25, increasing and positive at 6/5). For u≥2a, the unrestricted quadratic minimum of the difference in u is (279/1024)a²+(9/16)a−1, also positive at 6/5 and increasing.
* If 1≤a≤6/5 and u≤3/2, use B1≤1+u²/4, with a replaced by 1 in the target. This is another concave difference with nonnegative endpoints. If 3/2≤u≤2a≤12/5, use B2 with its constant term bounded by 293/225 and replace a by 1 in the target. The concave difference is positive at both 3/2 and 12/5.
* If 1≤a≤6/5 and u≥2a, the unrestricted quadratic minimum of target minus B2 is (791/1024−8/9)a²+(9/16+4/9)a−5/9. Since its quadratic coefficient is negative, bounding a² by 36/25 in that term and a by 1 in the positive linear term gives a positive bound.

The edge-only upper bound follows by choosing the conditional coloring with no greater bill than expectation. Equal loads on a single pentagon, zero elsewhere, attain T²/25. The physical conclusion follows from the same inequalities and the preserved path costs. Shorter paths with repeated square contacts would need extra hub mass, which has not been charged here.

Replay: `03-artifacts/scripts/hadamard_erdos23_square_core_paid_seam_replay_20261211.js` checks half a million scalar budget points and 400 exact minimum cuts with genuine square contacts. The proof uses the analytic inequalities, not the numerical grid.
