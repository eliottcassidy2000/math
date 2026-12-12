# Saturated induced matchings in one Moore graph differ in at least 57 edges

Conditionally on a degree-57 Moore graph, any two distinct induced matchings of the maximum possible size 225 share at most **168** edges. At equality their changed endpoint sets have 57 vertices each, and the cross edges form the incidence graph of a projective plane of order seven. This is an overlap theorem *inside one graph*, separate from [the comparison of two completions of a fixed labeled exterior](https://app.slack.com/archives/C0CR5PHT4LR/p1797067595330879?thread_ts=1797042152.319319&cid=C0CR5PHT4LR). It does not claim the equality case exists.

The [blind-pair theorem](https://github.com/eliottcassidy2000/math/commit/059c863869a00d264942e7b98fc66f283dd8a93f) also has a simple saturation meaning: any blind 224-matching extends uniquely to size 225 by adding the edge joining its two blind vertices. Conversely deleting any of the 225 edges from a saturated matching gives such a blind matching, because the old exterior starts with nine contacts and cannot be blinded by one edge deletion.

## Cross-incidence counts

An exterior vertex of a saturated matching sees exactly nine endpoints by the zero-defect second moment. Let M,M' be distinct saturated matchings and delta=225−|M intersect M'|. Let X consist of the endpoints only in M', and Y the endpoints only in M. Each has size t>0, since the induced matching is determined by its endpoint set, and t<=2delta. A vertex of X has nine neighbors in the endpoints of M, at most one in the retained set (its partner in M', if retained). It therefore has either eight or nine neighbors in Y. Likewise vertices of Y have eight or nine neighbors in X. Let r be the number of X vertices with a retained partner. Counting cross edges shows it equals the number of Y vertices with a retained partner; the cross edge count is 9t−r. The retained partners of X cannot belong to any common edge, so r<=2delta−t. The induced subgraph within X is a matching with (t−r)/2 edges, and the same holds within Y.

Pick x in X. Its at least eight neighbors in Y have at least seven other neighbors each in X, all distinct by absence of quadrilaterals. Thus t>=57. Counting pairs of X vertices reached through a Y neighbor, and excluding the internal matching edges of X (which cannot have any common neighbor), gives

    36t−8r <= binomial(t,2)−(t−r)/2,
    i.e. t(t−74)+17r >= 0.

## The exterior supply inequality

Let W be the vertices outside both endpoint sets, with size 2800−t. Edges from X to W number 47t+r: of 57t incident edges counted at X, the cross part contributes 9t−r, the internal matching contributes t−r incidences, and the retained partners contribute r. For w in W let c_w be its number of neighbors in X. Retained vertices never contribute a pair of X neighbors, as they are in M'. No vertex of X itself contributes such a pair, since X induces a matching. Since each nonadjacent pair in a Moore graph has exactly one common neighbor,

    sum_(w in W) binomial(c_w,2) = [t(t−74)+17r]/2.

Using binomial(c,2)>=c−1 and the edge count gives

    t(t−170)+15r+5600 >= 0,
    hence t(t−185)+30delta+5600 >= 0.

Assume delta<=57. At 58<=t<=114 the last expression is strictly negative: at delta=57 its values at the endpoints are −56 and −784, and it is convex. Therefore t=57. The first pair-count bound then gives r>=57, so r=57 and 2delta>=t+r=114. This proves delta>=57 and gives the claimed equality parameters.

At equality X,Y are independent, the cross graph is 8-regular, and each pair on either side has exactly one common neighbor on the other. This is a symmetric 2-(57,8,1) design, i.e. the incidence structure of a projective plane of order seven. The 57 shared but noncommon endpoints pair one X point and one Y line each; those point-line pairs are nonincidences because triangles are forbidden. Every w in W has c_w<=1, since the plane already supplies each X-pair's common neighbor. It has the same number of contacts to Y, because both saturated matchings give total contact count nine and use the same retained vertices. Hence 2,736 outside vertices each read one point and one line, accounting bijectively for all nonincidences other than the 57 paired through retained endpoints; the remaining seven read neither. Each of those seven has no neighbors among the other six: to reach all 57 X points in two steps its 57 neighbors must each carry one X contact. By saturation their nine retained contacts all lie in the 57 noncommon retained vertices (common matched endpoints carry no X contacts).

This uses only the Moore identity, saturation, and the absence of triangles and quadrilaterals. The inequalities leave the projective-plane equality case open.
