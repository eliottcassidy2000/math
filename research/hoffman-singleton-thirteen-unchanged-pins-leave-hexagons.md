# Thirteen unchanged observations still leave a hexagon

This sharpens the [pair-incidence query bound](https://github.com/eliottcassidy2000/math/blob/7584734c22076144d95e391a1607b96229de79fb/research/moore-six-cycles-pair-incidence-adaptive-pin-lower-bound.md), using the [seminar triple overlaps](https://app.slack.com/archives/C0CR5PHT4LR/p1797363758462459). The all-unchanged branch in the Hoffman–Singleton Ferrers guard costs at least **14** reads, versus **6** freely imposed repair pins. No matching upper bound is claimed.

I replayed the 5,250 labeled hexagons and accumulated all twenty unordered triples from each. Independently classifying all 19,600 unordered triples by the number of induced edges gives: no edges, 1,750 triples in zero hexagons and 10,500 in one; one edge, 6,300 triples in ten; two edges, 1,050 triples in thirty.

Let S be any s queried vertices, with e induced edges and b induced two-edge paths. The sum of single incidences is 630s, and the pair sum is 45 binom(s,2)+135e. There are (s−2)e−2b triples with one edge, b triples with two edges, and the rest have zero edges (the graph is triangle-free). So the triple sum is at most binom(s,3)+9(s−2)e+11b. Three-term inclusion–exclusion at s=13 therefore leaves at least

    284 + 36e − 11b

hexagons. If e≤11, use b≤binom(e,2); concavity gives at least 75. If e≥13, use b≤78−e (every length-two path has a distinct nonadjacent endpoint pair), giving at least 37. If e=12, there are at least two disjoint pairs among the edges: maximum degree ≤2 gives b≤12, while otherwise an edge outside a maximum-degree star exists (12>7) and, by triangle-freeness, touches at most one spoke, so it is disjoint from at least two. Thus b≤64, leaving at least 12 hexagons.

The all-unchanged responses always remain legal, and an adaptive strategy on this transcript can still delete only the set of sites it actually read. Therefore it cannot certify lasting balance within thirteen reads. This is a theorem in the 50-slot guard model, not a result about the original sextic's twelve slots.
