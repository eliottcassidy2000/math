# Exactly one blind vertex is impossible for a 224-edge induced Moore matching

Conditional on a degree-57 Moore graph and a 224-edge induced matching, the number of outside vertices with no neighbor among matching endpoints is **zero or two**. In particular any blind vertex forces the [saturated edge-rooted square grid](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde); there is no separate single-blind chart.

Let $U$ be the matching endpoints, $D$ the adjacency on the exterior, and $e(x)=|N(x)\cap U|-9$. The [exterior identities](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde) give
$$
 \sum e=-130,\qquad \sum e(e+1)=144,\qquad De=7e-2.
$$
An exterior vertex has degree $48-e(x)$ in $D$. The exterior has no triangles or quadrilaterals.

## The one-sided reduction

For completeness, here is [Euler's cage argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797067517451919). If there is a blind vertex $v$ (defect $-9$), it spends 72 of the total charge. Its neighbors have total defect $-65$ over 57 positions, so their negative magnitudes sum to at least 65. Their charge is at least $2(65-57)=16$. A positive vertex of weight $a$ spends at least $2a$, hence total positive mass is at most 28.

A positive vertex of weight $a$ has positive-neighbor mass $S\ge7a-2$. If there are $k$ positive neighbors, their other positive neighborhoods are disjoint and avoid the first neighborhood, by the absence of triangles and quadrilaterals. They contain total positive mass at least $7S-(a+2)k$, so the whole positive mass is at least $a+8S-(a+2)k$. Using $k\le S$ excludes $2\le a\le5$, and $a\ge6$ already forces $S>28$. So every positive vertex would have weight 1. The positive induced graph then has minimum degree 5. A vertex of degree at least 6 would have at least $1+6+6\cdot4=31$ vertices in its two-ball, so this graph would be 5-regular. [Wegner's cage bound](https://www.sciencedirect.com/science/article/pii/0095895673900038) requires 30 vertices for girth 5; if the girth were greater, the two disjoint depth-two branches rooted at the ends of an edge already require $2(1+4+16)=42$ vertices. Both contradict the mass bound. Consequently $e\le0$ everywhere.

## Excluding exactly one blind vertex

Put $\delta=-e$. Now $\delta\in[0,9]$, $\sum\delta=130$, $\sum\delta(\delta-1)=144$, and $D\delta=7\delta+2$. A zero vertex has total neighbor weight 2, so cannot meet any vertex of weight at least 3. A vertex of weight $b\ge3$ therefore has all $48+b$ neighbors of weight at least one, giving $7b+2\ge48+b$ and $b\ge8$.

Suppose there is precisely one weight-9 vertex $v$. It leaves 72 units of charge. There can be at most one weight-8 vertex $w$, which would spend 56 more. The 56 neighbors of $w$ all have positive weight and total weight 58, so $w$ cannot be adjacent to $v$: that would put eight extra units on top of the baseline 56. The 57 neighbors of $v$ must then have weights 1 or 2, and total weight 65, so eight are weight 2. They spend all 16 remaining charge, hence they are the only weight-2 vertices. But $w$ needs two weight-2 neighbors to reach 58, and at most one of them can be a neighbor of $v$ (else there is a quadrilateral). Thus weight 8 is impossible.

It follows that there are exactly 36 weight-2 vertices and 49 weight-1 vertices. The neighbors of $v$ are precisely the 49 of weight 1 and eight of weight 2. Let $X$ be the remaining 28 weight-2 vertices. A vertex $x$ of $X$ is not next to $v$ and has at most one neighbor in its wing $N(v)$, again by the quadrilateral prohibition. The neighbor weight of $x$ is 16 and all the weight-1 vertices lie in that wing, so parity forces $x$ to have no weight-1 neighbor. It must have eight weight-2 neighbors, with at most one in the wing. Thus the graph on $X$ has minimum degree at least seven and girth at least five. Its radius-two ball needs $1+7+7\cdot6=50$ vertices, contradicting $|X|=28$.

This closes the single-blind case. It neither constructs a degree-57 Moore graph nor rules out the two-blind saturated grid or a matching with no blind vertices.
