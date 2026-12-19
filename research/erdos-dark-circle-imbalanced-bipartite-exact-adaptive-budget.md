# Positive bipartite imbalance saves the last adaptive read

For any fixed t≥2 and k≥1 and all sufficiently large q, the adaptive budget against t wrong parity replies in K_(q−k,q), after the clean anchor and without rereads, is exactly

    (t+1)q+t.

This closes the one-read gap in the [bipartite boundary note](https://github.com/eliottcassidy2000/math/blob/e0ded8d0c9d93ce7f0d3d9d1c126e970127875a9/research/dark-circle-complete-bipartite-host-boundary-imbalance.md), whose larger-shore argument gives the lower bound. The balanced budget remains (t+1)q+t+1.

## Two one-edge-short vertices on the larger shore

Write d=t+1. Use the high-girth balanced d-regular bank from the boundary construction, taking its fixed girth and separation large enough that every original cut of size at most 2t+2 has a shore of size at most a fixed K, itself smaller than the girth. This uses the same fixed-cut construction as the [odd frontier](https://github.com/eliottcassidy2000/math/blob/5826735ae7a25fe79cef225e06cb8c3b43579711/research/dark-circle-adaptive-error-budget-exact-odd-frontier.md). Merge k distant pairs on the smaller shore as before. In one merged pair a,b, choose one edge at each old representative, with distinct larger-shore endpoints u,v. Withhold both edges in the initial bank H. The merged smaller-shore vertex still has degree 2d−2≥d. Exactly u,v have degree t, and H costs dq−2 reads.

The reserves u,v are far apart before and after restoring at most one of the withheld edges. For instance, in H a short path from u to any merged site would lift up to its first merged site to a path from u to an old marked representative. For the original neighbor a the removed edge and high girth forbid such a path; all other representatives were chosen far apart. The original u,v themselves were also far apart. Restoring u's withheld edge cannot shorten the distance from v to the common merged site below the old large bound unless the path already travels from v to u. Thus the two radius-two edge neighborhoods in H are disjoint.

For a cut of H or the once-restored bank of size ≤2t, put split representatives back on the same side and restore all omitted edges. The original cut size is ≤2t+2 and its smaller old shore has size ≤K. The corresponding quotient shore has at most K vertices and induces a forest by the high-girth quotient construction. No component contains both remaining degree-t vertices, by separation. Its cut size is at least

    (t−1)s+2c−a,

where s is its size, c its component count, and a the number of degree-t vertices (a≤c). Hence only singletons, adjacent pairs, the two nonadjacent deficient vertices together, and (only for t=2) connected triples containing a deficient vertex can be small. Higher degrees only remove possibilities.

## If the nearest candidate has a lie left

Choose a nearest first-bank word with b<t suspect edges. Leave as deficient the reserve z with fewer suspects in its radius-two edge neighborhood (at most floor(b/2)). Restore just the other withheld edge and query it. Relative to the same base word the new number of suspects is b'∈{b,b+1}; that query does not touch the quiet neighborhood. We have t+1 finishing reads left.

For a flip with cut size s and a suspect-edge count c across it, the remaining allowance is t−b'−s+2c. No adjacent pair or triple containing z is feasible: it would have s≥2t−1, while 2c≤b≤b', giving negative allowance. No nonadjacent deficient pair remains. The singleton z, if feasible, has allowance 2c−b'≤0. In particular it is possible only for even b'=b, with exactly b/2 incident suspects. If z is absent from the candidate alternatives, the ordinary singleton/adjacent-pair [finishing argument](https://github.com/eliottcassidy2000/math/blob/a2cfc551ea783b7af3ea5f6fed0a800a1923f268/research/dark-circle-adaptive-error-budget-exact-even-frontier.md) uses at most t+1 reads. That argument only requires the displayed mismatch counts and the cut list, not nearestness after the new answer.

If z is feasible and b=0, there are just base and z, with allowances t and 0. If z is feasible and b>0, then b'=b<t is even. Each ordinary singleton requires at least b/2+1 incident suspects, so at most one exists: two sites have combined suspect degree at most b+1. Its allowance is at most b−1, and no pair of two ordinary sites is feasible at b<t. Thus the sum of allowances plus the number of nonbase alternatives is at most (t−b)+(b−1)+2=t+1. This is the same finishing potential: a fresh comparison with an unaffected reference on the opposite shore reduces it by at least one while two candidates remain.

## If every candidate already spent all lies

Here b=t at a nearest first-bank word. Skip both withheld reads. All future replies are truthful; t+2 queries are available. It suffices to bound the nonbase alternatives by t+2, since each query can remove at least one candidate. All feasible flips cut at least one suspect and have size at most three, so the varying set is bounded in t, using the degree bound and the small-cut list. Fresh references on the opposite shore are available for sufficiently large q.

For t≥3, a singleton needs at least ceil(t/2) incident suspects. There are at most three such sites if t=3 and at most four if t≥4. A nonadjacent deficient pair is unique. An adjacent pair must cut *every* suspect (its cut is at least 2t−1). If two suspects are disjoint there is at most one connector between their endpoint sets by girth≥5. Otherwise the suspects form a star, and the adjacent pair uses its center and a nonsuspect edge: a regular center has one such edge, a deficient center none, and a higher-degree center can only pair with a deficient neighbor, of which there is at most one. Thus at most one adjacent pair. The totals are at most five for t=3 and six for t≥4.

For t=2, first let the two suspects be disjoint. Without a triple there are at most two deficient singleton alternatives, one adjacent pair and one nonadjacent deficient pair. A triple must cut both suspects, which then both meet the radius-two edge neighborhood of its deficient site z. This excludes any second deficient site in a triple, or in a competing nonadjacent pair; at most one deficient singleton remains. The triple itself is unique: in the local tree after cutting the suspect edges, it must contain z and the two endpoints on z's side of the cuts. If those sites have a two-vertex hull, the other hull vertex must be a regular neighbor with one unused edge (one edge goes to z and one is suspect), and z has no unused edge since its degree is two. In every other feasible case the three sites of the hull already determine the triple. Higher-degree vertices cannot occur in this triple, by its cut bound.

If the two suspects at t=2 have a shared center, its degree must be at least four, since otherwise flipping it would improve the nearest discrepancy count. Only the center or a deficient suspect leaf can be a singleton, with at most one such leaf. A nonadjacent deficient pair cannot cut both suspects. An adjacent pair again must contain the center and has at most one option as above. A triple cannot contain the higher-degree center by its cut bound; if it avoids the center and cuts both suspects it must connect the two leaves by a length-two path, giving a forbidden four-cycle. This finishes the t=2 count.

The two branches cost at most (dq−2)+1+(t+1) and (dq−2)+(t+2), respectively. The merged site pays for two missing incidences on one shore, and feedback restores only the less quiet reserve. No within-shore comparison is used.
