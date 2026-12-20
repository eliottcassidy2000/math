# The theta's 8/7 premium becomes 6/5 on four paths and approaches 4/3

In the [mixed-depth selector model](https://github.com/eliottcassidy2000/math/blob/7894b54b5cd047242ea564ea001b9806621f867b/research/gauss-project11-theta-sharp-mixed-depth-ratio.md), replace the theta's two matching paths by k≥2 paths that agree for s layers and then split into k distinct children. A further path disagrees from the first active layer and stays alone. After the split there are n active layers, counting the split itself. A common initial stem may be discarded. Among all positive prices, choices of s,n and labels with this precise two-stage trie, the exact maximum ratio of common to independent cost is

    4k/(3k+1).

It equals 8/7 at k=2, 6/5 at k=3, and tends to 4/3. This is an exact bound for the stated trie and a lower bound for general (k+1)-path hosts, not a global bound for those hosts or for arbitrary graphs.

## Optimize the two stages

Collapse internally disjoint paths to their totals and least edge prices as in the linked theta proof. Let A be the total price of the k coherent paths, m their largest individual price, and c the lone-path price. If c≤m, there is one common optimal branch inside the coherent group. If c≥A, the lone path is optimal throughout. Otherwise m<c<A, the separate cost is sc+nA and the common premium is

    min{s(A−c), n(c−m)}.

Indeed choosing the lone path loses only the s initial layers, while the best choice inside the coherent group loses only the n later ones. Normalize x=c/A and y=m/A. For fixed x,y, as a function of n/s the premium divided by separate cost increases to the crossing (1−x)/(x−y) and decreases thereafter. At that crossing the total ratio is

    (1−y) / [1−(1+y)x+x²].

The denominator is minimized at x=(1+y)/2, which belongs to (y,1). The result is 4/(3+y), decreasing in y. Since y≥1/k, the desired upper bound follows. The equality conditions are equal coherent path prices, c/A=(1+1/k)/2 and n=s.

## Realizable equality

If the residue field has at least k elements, use priced paths with weights 2 on each of the k coherent paths and k+1 on the lone path. At depth 2s choose the coherent totals π^s α_i with distinct residue representatives α_i, and choose the lone total 1. The coherent paths share exactly the first s residue layers and split at the next one. This realizes the claimed ratio, including at depth two. For a simple graph, use k+1 internally disjoint paths of length two, assigning the desired least price on each path and placing the total on one of its oriented edges. Subdivision gives arbitrary girth without changing the ratio. In particular four paths give a strict increase over the theta when the residue field has at least three elements.

This comparison is about the finite selector model. It neither constructs an absolute shtuka nor asserts the sharp ratio for tries with several successive partial splits.
