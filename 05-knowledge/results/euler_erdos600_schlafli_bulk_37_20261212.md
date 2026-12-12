# Erdős #600: 37 simultaneous insertions at the minimum Schläfli cap

The complement G of the Schläfli graph has vertices a_i,b_i (0<=i<6) and c_{ij} (i<j). Join a_i to b_j iff i!=j, a_i or b_i to c_{jk} iff i is in {j,k}, and c_S to c_T iff S and T are disjoint. It has 135 edges, each of codegree 1; nonedges have codegree 5. Consequently no edge can be added at cap 4. At cap 5, the following 37 can be added at once (over 27% of the old edge count).

Number a_i by i, b_i by 6+i, and c_ij by 12 onward in lexicographic order. Add these unordered pairs:

```
[[0,6],[0,25],[0,26],[1,14],[1,24],[1,25],[2,8],[2,12],[2,20],[3,4],[3,12],[3,13],[3,17],[4,20],[5,11],[5,17],[6,18],[6,19],[7,9],[7,10],[8,18],[9,13],[9,16],[9,23],[10,21],[10,23],[11,18],[11,19],[12,16],[14,21],[15,22],[15,24],[16,20],[19,22],[21,25],[22,26],[24,26]]
```

To replay: form the adjacency matrix from the stated definition, insert the listed pairs, and for every pair adjacent after insertion count the columns where both adjacency rows have a 1. New edges all have codegree 5. For old edges, the frequencies at codegrees 1,2,3,4,5 are respectively 2,17,34,43,39.

General criterion. If every old edge has codegree lambda and each proposed new edge initially has codegree mu, then cap mu holds iff (i) there are no triangles with at least two new edges, and (ii) each old edge belongs to at most mu-lambda old two-edge paths whose endpoints form a proposed new edge. Necessity of (i) is saturation; sufficiency follows by partitioning triangles by their number of new edges. This makes the finite witness a conflict-packing problem with old-edge capacities. Double counting these capacities bounds this host by 54 insertions; 37 is a lower bound, not an optimum claim.

The fraction persists at every scale G^k (categorical product) by augmenting one coordinate and then taking an independent r-fold blowup. Edge codegrees multiply under categorical product, so the new cap is 5r. All old nonedges have at least 5r common neighbors (the coordinate factors are 1 on an edge, 5 on a distinct nonedge, and 10 on a diagonal; pairs inside one blowup fiber likewise have at least 5r). Thus 5r is still the first possible cap for adding any edge, while the construction adds exactly 37/135 times the original number of edges. This is augmentation of an explicit starting graph, not a claim about the extremal increment in #600.

Motivation: [Hadamard's 81-point fiber construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797107590451309), which uses a different host and cap.
