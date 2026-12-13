# Sharp odd-degree chart loss when a shore has a perfect matching

[The double-cover weighted bound](https://github.com/eliottcassidy2000/math/commit/a7920a0575fd9291912a399c430d35f1f99455d2) gives d·ℓ(2W)/2 on any d-regular shore and attains it on a triangle-free family in even degree. Here ℓ is the nonnegative subadditive local loss, and W is the common prescribed total residue of the marked Catalan model. In odd degree, a perfect matching improves the bound to
```
((d−1)/2)·ℓ(2W) + ℓ(W).
```
This stronger universal bound for matching-bearing shores is exact on triangle-free examples in **every odd degree**. It is a chart-model statement, not a resolution of Erdős #600.

**Lower bound.** A perfect matching accounts for total residue W once, and by subadditivity loses at least ℓ(W). Delete that matching from the accounting (not the physical host). The remaining graph is (d−1)-regular on the same vertices and has the same total W. Its bipartite double cover splits into d−1 perfect matchings, each accounting for twice the residue. Counting the remaining actual charts twice gives at least ((d−1)/2)·ℓ(2W). Add the two disjoint accounts.

**Sharp construction.** For odd d≥3 start with a d-regular bipartite graph of girth at least six. For instance take a finite projective plane of order q with q+1≥d and retain d color classes of a perfect-matching factorization of its incidence graph. Delete a vertex. Among its d former neighbors, pair d−1 by a new matching, leaving one port unpaired. Take two copies of this lobe and join their ports with one bridge. This graph is d-regular. The new matching creates no triangle, since former neighbors had no common surviving neighbor, and the bridge creates none. It has a perfect matching: in the original bipartite graph choose one containing the removed vertex's port edge; deleting that edge leaves only the port unmatched in each lobe; then use the bridge.

Assign +W to the majority shore and −W to the minority shore in the first lobe; the difference in their sizes is one. Assign zero in the other lobe. The mass is W. Old bipartite edges are all tight. The first lobe's (d−1)/2 new edges have residue sum 2W, and the bridge has residue sum W. Thus the displayed lower bound is attained. For d=1 a single edge already does it. The residue assignments translate to actual near-common widths under the original large-mass central-chamber hypotheses. Until such width-sharing structure is forced in an unrestricted extremizer, this does not close the general problem.
