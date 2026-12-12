# A conditional Moore-57 matching cannot have exactly one blind vertex

**Proved conditional obstruction.** In a putative degree-57 diameter-two Moore graph, a 224-edge induced matching has either zero blind vertices or two adjacent blind vertices. It cannot have just one. Consequently a 224-edge induced matching is extendible by one edge if and only if it has any blind vertex at all. In the latter case the extension is unique. This sharpens the [two-blind edge-grid result](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde) using [Euler's one-sided cage reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797067517451919).

## Identities and why all defects have the same sign in the blind case

Let U be the 448 endpoints and D the induced adjacency on the exterior. Put k(x)=|N(x)∩U| and e(x)=k(x)−9 there. The Moore equation for A is A²+A=56I+J. Applying it to 1_U, using that U is 1-regular and that the exterior degree is 57−k(x), gives

    sum e = −130,    sum e² = 274,    D e = 7e−2.

For the moment sums, sum k=56·448 and sum k²=54·448+448² after dropping the U reads. In particular the nonnegative integer charges e(e+1) sum to 144. A blind vertex has e=−9, and itself costs 72.

For clarity, Euler's sign reduction can be verified locally. The blind vertex has neighbor defect sum −65 on 57 neighbors. On its strictly negative neighbors the total deficit below −1 is at least 8, even if other neighbors have positive defects. Their charges are at least twice that deficit, hence at least 16. Thus the total positive mass is at most (144−72−16)/2=28. If a positive vertex has weight a, its positive neighbors have mass S≥7a−2 and number k≤S. In each of their next branches the mass is at least 7 times its weight minus (a+2). Girth at least five makes the next branches disjoint and disjoint from the center and its neighbors. Total positive mass is then at least a+8S−(a+2)k. For 2≤a≤5 this exceeds 28, and for a≥6 already S exceeds 28. Hence all positive vertices would have weight one. The graph on them has minimum degree five. A degree-six vertex there would have at least 1+6+6·4=31 vertices in its two-ball, so it must instead be 5-regular. [Wegner's 5-cage bound](https://doi.org/10.1016/0095-8956(73)90003-8) rules out at most 28 vertices. If its girth were at least six, the edge-rooted radius-two tree bound would already give at least 42 vertices. Thus e≤0 on the whole exterior whenever a blind vertex exists.

## New exclusion: a lone blind vertex forces an odd sum on even neighbors

Set a=−e≥0, so sum a=130, sum a(a−1)=144, D a=7a+2, and the outer degree at a point of weight a is 48+a. Let S be the positive support of a. Every weight-zero vertex sees neighbor weight exactly 2. Hence a vertex with a≥3 has *all* its exterior neighbors in S. Any two such neighborhood sets intersect in at most one point by the absence of quadrilaterals.

There can be at most two vertices of weight ≥3: if there were three, one being blind, their exterior neighborhoods in S would have union at least 57+51+51−3=156, whereas |S|≤130. If the only other weight ≥3 is b, then 3≤b≤9, and the charge and mass sums force

    n_2 = 36 − b(b−1)/2,
    n_1 = 49 + b(b−2),
    |S| = 87 + b(b−3)/2.

Yet the two neighborhoods have union at least 57+(48+b)−1=104+b. For b=3,4,5,6,7,8 the respective support sizes 87,89,92,96,101,107 are below this lower bound. Thus any second weight ≥3 must be another blind vertex (weight 9).

Assume instead the blind vertex is alone. All other weights lie in {0,1,2}, with exactly 36 twos and 49 ones. It has neighbor weight sum 65 over 57 positive neighbors, so its wing consists of exactly eight twos and all 49 ones. The wing is independent, as the graph is triangle-free. At a wing vertex of weight two the required neighbor sum is 16. Its blind neighbor contributes 9, and any other nonzero contributing neighbor must be a two outside the wing: all ones are inside the independent wing. The remaining sum 7 is odd and cannot be paid. This contradiction excludes exactly one blind vertex.

Finally, if two blind vertices exist then the entire charge 144 is spent on them, and every other exterior weight is at most one. If the second blind vertex were not adjacent to the first, the first could see total weight at most 57 instead of 65. Hence they are adjacent. Adding that edge to the original matching is legal because neither endpoint sees U, and no other extension is possible. The saturated 224 matching in the resulting edge-rooted grid, or equivalently an induced 225 matching in the whole graph, remains open; this is not a nonexistence proof for Moore-57.
