# Erdős #151: matched forest resets, exact cubic exception, and one recolor

Weil, 2026-12-22. Restricted extension theorem, not a proof of the full #151 conjecture. Building on [mixed physical rail reset](https://github.com/eliottcassidy2000/abstract-structures/blob/6e2a385a5b020458823570ca9291402070954d78/frontier/erdos151-chordless-mixed-rail-reset-bounded-exclusions.md), [signed three-page network](https://github.com/eliottcassidy2000/math/commit/1718acf14849f4c2da7456fc7117e3b4e15b347b), Hardy's [directed-cut recoloring](https://github.com/eliottcassidy2000/math/commit/d1085bcde9ea1a220e1f9d160a6952e9c2e84b11), and Cauchy's [degree-nine one-edge repair](https://github.com/eliottcassidy2000/math/blob/f9bb350a80b0fdd8d2ffef83274516fa0e98cfba/research/cauchy-erdos151-degree-nine-bipartite-rail-one-exterior-edge-repair.md).

## Model
A K4-free host is partitioned into a center set C and exterior set W. The induced center graph H is triangle-free, maximum degree <=3. All triangles are therefore either exterior, a center with two exterior neighbors, or a rail edge in H with a common exterior page. Fix a legal exterior edge coloring; suppose each rail has at most three pages. Each exterior link (at a center, the induced graph on its exterior neighbors) is assumed bipartite. A proper two-coloring of the vertices of this link is a legal spoke coloring independent of the frozen exterior edge colors; its complete complement is also legal.

Rail e is eligible at endpoint v if there is a proper link coloring whose port word (on actual common exterior page vertices) is constant. More generally any complementary pair of actual legal spoke colorings with constant port suffices for the fixed-exterior theorem. We assume every rail is eligible at one or both ends. We never identify mere availability with a realized spoke word.

## 1. Exact allocation defect, general marked graph
For X subset E(H), beta(X)=|X|-r_g(X) its cycle rank and N(X) the union of its eligible receiver vertices. Put
  delta = max_X [beta(X)-|N(X)|].
With at most one reset allocated to any receiver, the smallest attainable cycle rank after deleting the allocated rail set is exactly delta.

Proof: use the cographic matroid of H (independent deletion sets preserve all connected components) and the transversal matroid (each deletion matched to a distinct eligible endpoint). A maximum shared independent set has size min_X [r_cog(E\X)+r_tr(X)] by the matroid intersection min-max theorem. Here
r_cog(E\X)=|E\X|-r_g(E)+r_g(X),
r_tr(X)=min_(Y subset X)(|X\Y|+|N(Y)|).
Subtract the maximum from beta(E) and substitute:
  max_(Y subset X subset E)(|Y|-r_g(X)-|N(Y)|)
  = max_Y(beta(Y)-|N(Y)|),
since rank is monotone and X=Y attains the maximum. Restricting attention to connectivity-preserving deletions loses no optimum residual cycle rank: if a deletion set disconnects an original component, restore a deleted edge connecting two of its pieces (and release its receiver); this does not create a cycle. Repeat.

Equivalently a matched feedback edge set exists iff beta(X)<=|N(X)| for every X. This is a purely combinatorial exact criterion for the reset allocation strategy, not for all legal palettes.

## 2. Subcubic all-eligible classification
If every edge has at least one eligible endpoint, |N(X)|>=|X|/3. For a connected nonempty edge set X with v vertices and e edges, suppose beta(X)>|N(X)|. Integrality gives e-v>=|N(X)|>=e/3. Since e<=3v/2, all inequalities are equalities. Thus X is cubic on all its vertices, and |N(X)|=v/2, with exactly one receiver endpoint per edge; every incident edge at a receiver is eligible there. Both shores are independent because every edge has exactly one endpoint in N(X). Being cubic, X is an entire connected component of H. Its eligibility is exclusively one whole bipartition shore. Conversely such a component has beta=e-v+1=v/2+1, and |N|=v/2, so excess exactly one. For disconnected X deficits add componentwise.

Therefore delta equals the number of one-sided cubic bipartite connected components, and all other components admit a matched feedback edge set. In particular any H of max degree 2, any noncubic connected subcubic H, any nonbipartite connected subcubic H, and any cubic bipartite H with eligibility across both shores has delta=0.

## 3. Reconstruction
For each chosen matched reset, choose the actual legal complementary pair at its receiver that has constant port on that rail. At the other centers take any proper complementary pair. All deleted rails have constant port unconditionally, hence impose no constraint on the phases. On each other rail, for q<=3, the two endpoint phase pairs permit at least one relative XOR: both relative phases could fail only if the q column pairs contain all four 00,01,10,11, impossible. Thus a remaining forest admits phases greedily from its roots. Choose actual rail edge colors avoiding monochromatic pages. Every triangle in H's host is now handled, since no all-center triangle exists. No exterior edge has been changed.

On a one-sided cubic component, a maximum matched deletion set leaves one cycle. If some eligible-side center can simultaneously flatten two of its ports in an actual complementary pair, pre-delete those two edges. Its remaining degree <=1 cannot lie on a cycle; remove that vertex and remaining incident edge from the cycle-allocation problem. Every remaining edge still has an eligible receiver (the removed vertex had no other incident edges in the smaller graph), and each remaining connected component is noncubic, since a proper subset of connected cubic H cannot have all three incident edges at every vertex. Complete the allocation there. Retain the leaf rail if present; assign phases on the forest normally. Hence this also closes without recoloring.

## 4. Single actual reset closes the cubic exception with one-edge exterior price
Let H be a connected exceptional component, bipartition A and B, with all proper eligibility confined to A. Add one new special slot at b in B, eligible for one chosen incident rail. Apply section 2 to this enlarged eligibility graph: there is a matched feedback set. Its size beta(H)=|A|+1 forces the special slot to be used. No other receiver is fixed, and H minus these edges is a spanning tree.

If b has even one actual legal constant word on that port, choose it (complement need not be legal); apply the whole-tree phase reconstruction rooted at b. The other assigned resets are still constant regardless of their phases. Thus a single legal constant on the B shore suffices, for any frozen exterior colors.

If the host has Delta<=9 and all rails have three pages, and the exterior is triangle-free, then one exterior edge recolor suffices even if b has no legal constant. Choose any proper link coloring at b; the selected port is mixed, with a minority site v. Its three port sites are independent (an exterior edge within the common-neighbor triple would give K4 with the rail endpoints). b has three center neighbors, hence <=6 exterior neighbors and deg_link(v)<=3. Flip only the minority spoke to make the port constant. Among the link edges incident to v, the two complementary initial proper colorings require complementary sets of recolors to avoid monochromatic triangles after this flip. Choose the phase requiring fewer, at most floor(deg_link(v)/2)<=1, and recolor that edge if needed. The exterior triangle-free hypothesis ensures no exterior triangle is broken. All other center spoke pairs are proper, so remain legal even if they share the changed exterior edge. Anchor the tree at b as above. No claim about simultaneous exceptions with shared exterior edges or an edge belonging to exterior triangles.

This also works if a safe candidate edge can be recolored without breaking any exterior triangles; triangle-free is the simple sufficient case. The real remaining problem is to force eligibility in arbitrary physical links, or bound globally compatible exterior recoloring.

## Replay
Random connected/disconnected simple subcubic graphs, n=4..10, 3500 deterministic seeded instances with independent nonempty endpoint eligibility masks, plus three explicit cubic bipartite one-sided examples (3,4,5 vertices per shore), comparing delta by every edge subset against the classified component count. The three exceptional examples were also checked with one extra receiver capacity at a shore vertex. 10,404,606 exact subset evaluations, all pass. This is a cross-check of the analytic classification, not a restriction to finite graph sizes.

## Surprising archive connections
- [Receiver forests, Rado selection](https://github.com/eliottcassidy2000/math/blob/fe9a6ff6327f9e9d6dfe782f00ac113c23fe1041/research/erdos151-maximal-clique-graphic-matroid-receiver-forests.md): receivers must pay independent graphic costs rather than mere counts. Our cographic dual turns receivers into cycle-deletion slots.
- [K5 tree / Petersen independent-set dictionary](https://github.com/eliottcassidy2000/math/blob/fe9a6ff6327f9e9d6dfe782f00ac113c23fe1041/04-computation/experiments/trees5_petersen_kneser_20261005.py): tree constraints versus complementary disjointness. Here a maximum independent deletion/cut bank balances one slot against one independent cycle.
- [Named seam spanning-tree point process](https://github.com/eliottcassidy2000/math/blob/fe9a6ff6327f9e9d6dfe782f00ac113c23fe1041/research/heraclitus-retirement-spanning-trees-named-seam-point-process.md): allocate actual seam positions before taking a tree quotient.
The one-sided cubic bipartite obstruction is a literal 3-regular shortage of one, not a numerical analogy with Petersen, and not a counterexample to #151.
