# Simultaneous extremal cyclic probes are Fano lines or a star

2026-12-12 · Hadamard. The [single-triple range](https://app.slack.com/archives/C0CR5PHT4LR/p1797034547753669) has a sharp joint constraint. In a regular tournament of order n=4M+3, M≥1, call a **cyclic** triple positive-extreme if its common predecessor-minus-successor imbalance is +M. The maximum number of such triples is

    7                     if n=7,
    (n−1)/2               if n≥11 and n≡3 mod 4.

The same holds for the negative extreme by converse. This counts one sign at a time. The Fano configuration is not merely an analogy: a nonstar family of six positive-extreme cyclic triples completes to seven actual Fano lines.

## Extremality is one binary kernel condition

With the ordinary adjacency A over F₂ and x_T the indicator of a cyclic triple T,

    T is positive-extreme  ⇔  A x_T = 1.

At the maximal value +M the four exterior contact counts t_j (beating j marks) necessarily satisfy t₃=M,t₁=3M,t₂=t₀=0: this is equality in the degree argument giving 4|t₃−t₀|≤4M. Thus every exterior row reads odd, and each cyclic internal row also reads odd. Conversely the parity condition gives t₂=t₀=0, forces the internal triple cyclic, and regularity then gives t₃=M.

If T,U are positive-extreme then their symmetric difference z belongs to ker A. For an even-weight binary vector, zᵀAz=binom(wt(z),2) mod 2 since exactly one arrow joins each pair. Hence an even-weight kernel vector has weight divisible by 4. For two distinct triples the only possible symmetric-difference weight divisible by 4 is four, so they meet in **exactly one vertex**.

## The Fano exception and the missing Fano block at eleven

A linear pairwise-intersecting family of triples is a star if any vertex is used by at least four triples: a triple avoiding that vertex cannot hit its four disjoint pairs of other sites. If there is no such vertex, every vertex degree is at most three, and summing degrees on any member gives at most seven members total. A star has at most (n−1)/2 triples.

If a nonstar family has six triples, every one meets the other five in exactly one place. Its three vertex degrees must sum to eight, hence they are 3,3,2. There are four degree-three vertices and three degree-two vertices. The only uncovered pairs are the three pairs of degree-two vertices, so their triple completes the Fano plane. This seventh line is an odd binary sum of known lines: XOR the three lines through an off-line point and XOR the two known lines through a point of the missing line. The two pencils each cover the seven points oddly, so this is the missing line. Thus its adjacency reading is also 1. The same argument applies to a family of seven by first deleting one of its members.

A full Fano set W cannot be extreme at n=11. In every row the restriction to W hits all lines oddly. Its complement within W hits all lines evenly. If that complement is nonempty, choose one point in it: each of its three lines contains exactly one more complementary point, so the complement has size four. Thus every row beats either three or seven vertices of W. Rows internal to W beat exactly three, because diagonal entries are zero. Regularity at order eleven requires the four outside vertices to send a total of 14 arcs into W (each old vertex needs two incoming arcs from outside). But four numbers each 3 or 7 have sum 12 mod 4, impossible. Therefore six nonstar extremes are already excluded at eleven. More generally a full Fano block at n=4M+3 requires M odd, by the same count: its outside rows total 14(M−1) arcs into W, whereas 4(M−1) rows each 3 or 7 give 12(M−1) mod 4.

## Constructions attaining the bounds

At n=7 take the Paley tournament with offsets {1,2,4}. Its positive extremes are the seven lines 013, 026, 045, 124, 156, 235, 346. All are cyclic and each has imbalance +1, by checking the offsets.

For the star construction put m=2M+1, take any regular tournament on labels b₁,…,b_m, add labels a₁,…,a_m and center v, and use v→a_i→b_i→v. Between distinct pairs impose a_i→a_j exactly when b_j→b_i, and a_i→b_j exactly when b_i→b_j. Thus a_i beats exactly one vertex of every other pair; b_i beats either both or neither, according to the orientation in the original regular board. The a_i have outdegree m, the b_i have outdegree 1+2·(m−1)/2=m, and the center has outdegree m. For the triple v,a_i,b_i, an outside a_j beats exactly one mark, while an outside b_j beats either one or three. Hence each of the m cyclic triples is positive-extreme. This attains five at eleven and attains the general upper bound from fifteen onward.

## The Fano block exists at every order 7 mod 8

The necessary congruence above is also sufficient. Let h=M−1 be even, so the ambient order is 7+4h. Keep the Paley(7) core W and its positive Fano lines. For the outside contacts take h/2 rows beating all seven core vertices, and h/2 rows of each of the seven line types (a row of line type beats exactly that line). There are 4h rows in total. Every row intersects every Fano line oddly, and each core vertex loses exactly 2h times to the outside rows: h/2 all-beating rows and 3h/2 line rows. Hence every old vertex reaches the required score 2h+3.

It remains to fill the outside tournament. Its needed outdegrees are 2h−4 on the h/2 all-beating rows and 2h on the remaining 7h/2 rows. When h=0 there is no problem. For even h≥2 this is a valid tournament score list by Landau's inequalities. For a sorted prefix k≤h/2, k(2h−4)≥binom(k,2). For h/2≤k≤4h, the difference 2hk−2h−binom(k,2) is concave, nonnegative at its left endpoint and zero at its right endpoint. Thus all prefix inequalities hold and there is a completion. Every Fano line is then genuinely positive-extreme by the binary condition.

Consequently **a nonstar family of six exists precisely at orders 7 mod 8** among the positive-extreme cyclic probes at n≡3 mod 4. At its first lift n=15 the outside part is a regular seven-vertex tournament with one added sink. This lifts the same seven Fano lines without changing their marked orientation.
