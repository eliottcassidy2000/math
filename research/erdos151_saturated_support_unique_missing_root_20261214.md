# Completing a missing root from a saturated two-step chart

**Theorem.** Fix integers r≥2 and 1≤μ≤r with N=1+r+r(r−1)/μ integral. Suppose a graph on N−1 vertices has maximum degree at most r, exactly r(N−2)/2 edges, no triangles, and at most μ common neighbors per distinct pair. Then it has a **unique** r-regular one-vertex completion. The completed graph is triangle-free strongly regular with parameters (N,r,0,μ). Uniqueness here fixes the given vertices and asks only for the adjacency set of the new one.

**Support consequence.** The maximum edge counts of triangle-free, K₂,₃-free support graphs on 14 and 15 sites are 31 and 35. Every 35-edge graph on 15 sites is the Clebsch graph with one vertex removed, and every 31-edge graph on 14 sites is Clebsch with two adjacent vertices removed, up to isomorphism. This sharpens the numerical deletion-chain exercise by recognizing the missing root, not only exhibiting a chain. It concerns support charts in the [wedge dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/af87d1e079be1a854862411b623ae8919e980105/abstract-concepts/erdos151-wedge-shore-incompatibility.md), not a realization as a host counterexample to Erdős #151.

## Force the deficit set and saturate everything outside it

Put δ_v=r−deg(v) and S={v:δ_v>0}. The total deficit is r, so |S|≤r. For any degree-r vertex v, a two-step count gives
```
r(r−1) − sum_(u~v) δ_u ≤ μ(N−2−r) = r(r−1)−μ.
```
The left side counts length-two paths from v with distinct endpoints. Every endpoint is a nonneighbor, since the graph is triangle-free. Summing over v outside S gives
```
μ(N−1−|S|) ≤ sum_(u in S) δ_u deg(u)
             = r²−sum_(u in S) δ_u² ≤ r(r−1).
```
But μ(N−1−r)=r(r−1), so all inequalities are equalities. Thus S consists of r vertices of degree r−1 and is independent (otherwise some deficit would not be sent outside S). Every vertex outside S sees exactly μ members of S. Every nonedge with at least one outside endpoint is saturated at μ common neighbors, since its outside endpoint's original two-step inequality is tight.

## The unsaturated block commutes into place

Let A be the adjacency matrix and B the symmetric correction supported on S×S defined by
```
B=(r−μ)I−μA+μJ−A².
```
Use B_S for the r×r restriction and J for the all-ones matrix of whichever size is indicated. Let M be the zero-one incidence matrix with rows outside S and columns in S, and Q=MᵀM. By independence of S,
```
B_S=μJ+(r−μ)I−Q.
```
The commutator satisfies [A,B]=μ[A,J]. Its outside-to-inside block gives M B_S=μ J: the degree of the outside endpoint exceeds the inside endpoint's by one. Since M J=μ J, it follows that Q(B_S−J)=0.

The vector of ones is an eigenvector of Q with eigenvalue μ(r−1), because the row sums of M are μ and the column sums r−1. On its orthogonal complement, the last identity becomes Q((r−μ)I−Q)=0. The trace of Q on that complement is exactly (r−μ)(r−1), from the r diagonal entries r−1 and the known eigenvalue. Hence all r−1 eigenvalues there are r−μ, including the zero case r=μ. This forces B_S=J on the whole space: on the orthogonal complement it is zero, and on the ones vector it has eigenvalue r. So distinct sites in S have exactly μ−1 common neighbors. Add a vertex adjacent to all of S: outside pairs are unchanged, inside pairs gain one common neighbor, and the new vertex has exactly μ common neighbors with every outside vertex. The graph is triangle-free, and the deficient sites were the only possible neighbors of a completing vertex.

## Edge counts and rigidity at 14 and 15

Write d_v for the degrees and use the endpoint-count inequality
```
sum_v binomial(d_v,2) ≤ 2*(binomial(n,2)−m).
```
For n=14 it excludes m≥33 by convexity (or first delete edges down to 33). If m=32, the right side is 118 and
```
sum_v (d_v−4)(d_v−5)/2 ≤ 2.
```
Only degrees 3,4,5,6 can occur, and at most two vertices have degree 3 or 6. A degree-six vertex would have at most one degree-three neighbor, so the sum of its six neighbor degrees is at least 23. Yet that sum is at most 2(13−6)+6=20, by the same two-step count at the single vertex. Thus there is no degree six. If a vertices have degree three, then 8+a have degree five and 6−2a have degree four. Each degree-five vertex requires at least four units of neighboring deficit relative to five: its five neighbors' degree sum is at most 2(13−5)+5=21. The lower-degree supply is at most 3·2a+4(6−2a)=24−2a, below the required 4(8+a). So m≤31.

At n=15,m=36, convexity and the global endpoint count force precisely three degree-four vertices and twelve degree-five vertices. Each degree-five vertex requires two units of neighboring deficit, demanding 24 from the degree-four vertices, whose total supply is 12. This rules out 36 and any larger count by edge deletion. With 35 edges, every vertex has degree at least four by the 14-site bound. Any degree d≥6 then has neighbor degree sum at least 4d, while the local upper bound is 2(14−d)+d; this forces 5d≤28, impossible. Hence apply the completion theorem with r=5, μ=2.

A completed 16-vertex chart is uniquely determined: the five root neighbors are independent, and each of the ten other vertices is labeled by its pair of root neighbors. Every such pair occurs once, as the root was already one of the pair's two common neighbors. Two such labeled vertices can be adjacent only when their labels are disjoint. Each needs three within-shell neighbors and there are exactly three disjoint pairs available. Thus the second shell is the Petersen graph and the completed graph is Clebsch. For existence, take even binary subsets of five labels and join two when their symmetric difference has size four. It is 5-regular and has adjacent codegree zero and nonadjacent codegree two. Delete one vertex to get 35 edges, or two adjacent vertices to get 31.

## Two deleted vertices at width fourteen

For this step use the 13-site bound 27 from the [nested support ceiling proof](https://github.com/eliottcassidy2000/math/blob/5f7a76ef3237ef93130ed161672a9f80fc47324c/research/erdos151_support_density_10_to_16_and_clebsch_shell_20261214.md). In a 31-edge 14-site chart, every vertex has degree at least 4 by deleting it and applying that bound. The local endpoint count gives 5d_v≤26, so every degree is 4 or 5. There are six degree-five vertices and eight degree-four vertices. The six cannot be independent: otherwise counting pairs of their neighbors gives 6·binomial(5,2)=60 common-neighbor incidences on just binomial(8,2)=28 pairs, which can carry at most 56.

Choose a degree-five root adjacent to another degree-five vertex. Its five neighbors are independent, with total contacts to the other eight vertices at least 4·3+4=16. Each other vertex sees at most two root neighbors, so all eight see exactly two, and exactly one root neighbor has degree five. The resulting pair labels are distinct: the root is already a common neighbor of each label pair, so two other vertices cannot share that label. The eight-site shell has exactly 31−5−16=10 edges, each between disjoint labels. It is therefore contained in an eight-vertex induced subgraph of Petersen, which has at most 15−6+1=10 edges, and reaches ten only when the two missing pair labels are adjacent in Petersen. Equality forces all allowable edges. Add those two label sites back with their two root-neighbor contacts and disjointness edges. This is exactly the Clebsch completion, and both added sites are adjacent. All adjacent pairs of Petersen are equivalent under permuting the underlying five labels, so the 31-edge chart at width 14 is unique up to isomorphism as well. This argument does not assume a priori that the eight degree-four vertices split into the two lost neighborhoods.
