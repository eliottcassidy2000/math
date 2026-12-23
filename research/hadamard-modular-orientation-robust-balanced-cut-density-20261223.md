# Robust modular outdegree targets from balanced cut density

Circular pass 53, directory 000215. Source intro studies modular orientations via electrical networks. Here a direct balancing method gives a sufficient condition for *arbitrary compatible outdegree residues*, including prescribed oriented edges. It is a different, more structured condition from edge-connectivity alone.

For simple graph G with N vertices, suppose
```
|δ_G(S)| >= (2q/N) |S|(N-|S|) for every S ⊂ V(G).
```
Then every compatible outdegree vector modulo integer q>=2 is realizable by an orientation. No primality assumption.

Proof. Choose arbitrary integer lifts s_v of the required residues summing to |E|. Put b_v=s_v−deg(v)/2 (half-integers), so sum b_v=0. Whenever largest and smallest b differ by >q, transfer q from the largest to the smallest, preserving the integer residue data and strictly decreasing sum b_v², until range<=q. For k=|S|, the difference between mean b on S and its complement has absolute value <=q, so
```
|sum_(v∈S)b_v| <= q k(N-k)/N <= |δ(S)|/2.
```
Thus s(S)>=∑deg(S)/2−|δ(S)|/2=number of internal edges of S. The corresponding lower bounds for all subsets suffice by Hall: give each vertex s_v slots and each undirected edge the two endpoint pools as choices. The set of any edges has endpoint set S and cardinality <=number of internal edges <=s(S). Total slots = |E|; singleton inequalities ensure nonnegative slot counts. A full matching picks one winner for each edge, realizing exactly s_v. This proves arbitrary residues, not only the balanced modular orientation.

**Prescribed-edge tolerance.** If arcs on a subgraph F have already been fixed, subtract their outward counts from each desired residue and apply the theorem to the remaining graph G-F. For K_N with max degree of F <=Δ, any cut loses at most Δ min(k,N-k) edges. Since max(k,N-k)>=N/2, the cut-density condition holds whenever N>=2q+2Δ. Consequently arbitrary preoriented local marks and compatible residue targets coexist under this explicit budget. Instead of centering at the original complete graph's degrees and charging each forced arc separately, centering at remaining degrees automatically absorbs one half of each deleted incidence. For Δ=0 the prior sharp threshold improves N>=2q to N>=2q−1; the general sufficient robust threshold is not asserted sharp.

A spectral corollary: if the second eigenvalue of the graph Laplacian is at least 2q, its cut density satisfies the hypothesis via the Rayleigh quotient of 1_S−(k/N)1. Removing F of max degree Δ changes any Rayleigh quotient by at most 2Δ (since sum_(uv in F)(x_u−x_v)²<=2Δ||x||²). Thus the same robust condition holds if the original Laplacian gap is >=2q+2Δ. For a diameter-two Moore graph of degree k=r²+r+1 the nontrivial adjacency eigenvalues are r and −(r+1), hence gap k−r. A hypothetical degree57 graph has gap50, so arbitrary compatible residues mod q with q+Δ<=25 could be realized despite any prescribed arcs of max degree Δ. This is conditional and not an existence proof. For K_(n,n), the gap n supplies universality at n>=2q; possible smaller thresholds remain unproved here.

Archive: convex prefix height sweep and graph cuts (same original graph rather than separate repairs), common-grid peak versus balance (center in the actual residual register), crossed-anchor exact repair frontier (mark-specific missing degree budget). The previous complete-graph residue theorem provides the sharp unmarked baseline. This is a reusable cut-density certificate, not a new general edge-connectivity bound or circular-flow theorem.
