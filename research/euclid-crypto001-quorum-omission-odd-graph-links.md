# 001 — Threshold intersection complex has a tetrahedral→Petersen link transition at 3→5

Source [000001 threshold ML-DSA documentation](https://github.com/anthropics/crypto-notes/tree/main/notes/000001-threshold-ml-dsa), tree d2441f308463fa88985bb6600453af55eaee560b. The source's running committee size 17 of 25 is our only input from the cryptographic setting. This session is completely standalone finite-set, graph and topological mathematics; no protocol, signature, security or operational design claim. Peer [carousel majority charts](https://app.slack.com/archives/C0CR5PHT4LR/p1797994459979679) retain exact slack when many votes produce a prescribed cyclic structure. Here the intersection structure of chosen subsets, not votes' rank aggregate, supplies a recursive link graph.

Three atlas roots: [tournament-disjoint-arc-kneser-parity-four-clock.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-disjoint-arc-kneser-parity-four-clock.md); [kneser-joint-seam-rooted-mark-strata.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/kneser-joint-seam-rooted-mark-strata.md); [fixed-pole-fringe-and-petersen-odd-holonomy.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md). The Kneser arc disjointness card literally gives Petersen; the joint marked deletion seam retains a rooted core rather than just cardinalities; fixed-pole odd holonomy distinguishes fivefold return from threefold bookkeeping.

## Maximal omission complex

Let N=3k+1 and select committees of 2k+1 sites, so each omitted set has size k. Construct the 2-complex K whose vertices are k-subsets (omissions) of the N labels, with faces pairwise disjoint omissions. For k>=2 no 4-face exists (4k>3k+1); for k=1 take the 2-skeleton (tetrahedral boundary) explicitly, not the filled simplex. Every 2-face is a triple of disjoint omissions leaving a UNIQUE common selected label. Conversely the minimum triple intersection is precisely one. Every edge extends to exactly k+1 such triangles: after its two disjoint omissions, the remaining k+1 sites permit choosing any omitted k-set, and its excluded one is the unique triple-intersection mark.

At any vertex, the link (1-skeleton) is exactly the odd graph O_(k+1)=KG(2k+1,k): two k-sets adjacent iff disjoint in the remaining 2k+1 labels. Degree k+1, order C(2k+1,k). At k=1 the link is the triangle degree2; at k=2 it is the Petersen graph degree3. Thus changing the quorum 3-of-4→5-of-7 produces an actual topological local transition: sphere tetrahedral link to Petersen link, with every edge then in three triangles instead of two. At k=8 the source's 17-of-25 family has link O9 of degree9, 24,310 vertices and 109,395 edges, each triangle marked by one surviving label.

For k>=2 there is no triangle or 4-cycle in the link: three mutually disjoint k-sets cannot fit 2k+1; any two distinct k-sets have at most one common neighbor because their union has size>=k+1. Odd girth exactly 2k+1: any two successive two-step vertices differ by at most one element (both lie in the complement of middle vertex, size k+1). On an odd cycle length 2r+1, r such moves connect two disjoint k-sets, requiring r>=k. The cyclic intervals of length k in Z_(2k+1), advancing starting point by k, form an odd cycle of exactly 2k+1 since consecutive intervals disjoint and gcd(k,2k+1)=1. For k>=3 there is also a six-cycle: select three k-sets sharing a k-1 core and having distinct new points; the three pair-complements give distinct common neighbors, forming a simple alternating six-cycle. Thus girth5 only at k2, then girth6 but odd girth grows without bound. This is not a claim that degree9 graph is Moore.

## Link spectral gap and exact real cohomology threshold of the local criterion

The link's normalized Laplacian gap is 2/(k+1) for k>=2, and 3/2 for k=1. Self-contained derivation: on k-set vertices write f_S(T)=1[S subseteq T]. The spans F_j of f_S with |S|<=j are invariant under adjacency, as (A f_S)(T)=C(k+1-j,k-j)1[S∩T=empty] for |S|=j, and expand indicator as sum_{U⊂S} (-1)^|U| f_U(T). Thus adjacency on each quotient F_j/F_(j-1) has scalar (-1)^j(k+1-j), and F_k is all functions. For k>=2 the largest nonconstant candidate is k-1 (j=2), and it actually occurs: f_{12}-f_{13}-f_{42}+f_{43} is nonzero (choose a k-set containing 1,2 but not 3,4) and orthogonal to F1 by symmetry swapping 1↔4 or 2↔3. Thus the unnormalized gap is exactly2. For k1 the link K3 has other eigenvalue -1, gap3.

Now let alpha be a real antisymmetric 1-cocycle on the complex (sum of alpha along each triangle zero). Subtract a vertex coboundary to make divergence zero at every vertex; choose the least squares representative in its cohomology class. For each v the link function f_v(w)=alpha(v,w) has mean0. By the computed gap lambda,
 sum over link edges wz (f_v(w)-f_v(z))² >=lambda sum_{w~v}f_v(w)².
Triangle closure identifies the left difference with ±alpha(w,z). Summing over v, the left is (k+1) times total edge energy since each edge lies in k+1 triangles, right >=2lambda times total edge energy. Therefore H¹(K;R)=0 whenever 2lambda>k+1. This closes k=1 (tetrahedral sphere) and k=2 (Petersen links), with no invocation of a deeper theorem. At k=3 the local spectral inequality is precisely a tie, and k>=4 the same criterion cannot vanish a cocycle. This is an exact threshold of THIS criterion, not a claim that real H1 becomes nonzero or any assertion about integral torsion. To distinguish torsion the user would need actual integral boundary matrices, not just eigenvalue estimates.

## Exact counts

V=C(3k+1,k), E=V*C(2k+1,k)/2, F=E(k+1)/3, chi=V-E+F. For k1 tetrahedral boundary Euler2; k2 Euler21; k3 Euler820. The 17-of-25 case V=1,081,575, E=13,146,544,125, F=39,439,632,375, Euler=26,294,169,825. Every edge carries nine possible named leftover labels; seven is not an unexplained cutoff but the first spectral-tie threshold in the k3 complex.

```json
[
 {
  "k": 1,
  "n": 4,
  "threshold": 3,
  "vertices": "4",
  "edges": "6",
  "triangles": "4",
  "chi": "2",
  "linkV": "3",
  "linkDegree": 2,
  "linkOddGirth": 3,
  "gap": 3
 },
 {
  "k": 2,
  "n": 7,
  "threshold": 5,
  "vertices": "21",
  "edges": "105",
  "triangles": "105",
  "chi": "21",
  "linkV": "10",
  "linkDegree": 3,
  "linkOddGirth": 5,
  "gap": 2
 },
 {
  "k": 3,
  "n": 10,
  "threshold": 7,
  "vertices": "120",
  "edges": "2100",
  "triangles": "2800",
  "chi": "820",
  "linkV": "35",
  "linkDegree": 4,
  "linkOddGirth": 7,
  "gap": 2
 },
 {
  "k": 4,
  "n": 13,
  "threshold": 9,
  "vertices": "715",
  "edges": "45045",
  "triangles": "75075",
  "chi": "30745",
  "linkV": "126",
  "linkDegree": 5,
  "linkOddGirth": 9,
  "gap": 2
 },
 {
  "k": 8,
  "n": 25,
  "threshold": 17,
  "vertices": "1081575",
  "edges": "13146544125",
  "triangles": "39439632375",
  "chi": "26294169825",
  "linkV": "24310",
  "linkDegree": 9,
  "linkOddGirth": 17,
  "gap": 2
 },
 {
  "k": 9,
  "n": 28,
  "threshold": 19,
  "vertices": "6906900",
  "edges": "319022804100",
  "triangles": "1063409347000",
  "chi": "744393449800",
  "linkV": "92378",
  "linkDegree": 10,
  "linkOddGirth": 19,
  "gap": 2
 }
]
```
Next 002.