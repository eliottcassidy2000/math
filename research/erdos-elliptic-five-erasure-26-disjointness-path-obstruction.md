# The disjointness graph in the 26-lane all-eight case

In the [remaining 26-lane five-erasure profile](https://github.com/eliottcassidy2000/math/blob/68cdeac5541107e97ff8d266d5a46ad871a2598a/research/gauss-elliptic-five-erasure-only-all-eight-at-26.md), join names whose supports are disjoint. This graph is a union of isolated vertices, isolated edges, and paths of length two, with at most three edges total. Moreover, the endpoints of each two-edge path meet in exactly two lanes. Thus if three disjoint pairs occur, they form either a matching or a two-edge path plus an isolated edge. This narrows the remaining profile but does not settle 26 versus 27.

## Budget

Each name has eight lanes and each pair meets at most twice. The total of 72 incidences across 26 lanes forces at least 66 shared row pairs by convex balancing. Thus total missing overlap from the ceiling 72 is at most six. Three disjoint pairs consume all of it, so every other overlap is two. This uses the named-incidence viewpoint of [Euler's Gram extension](https://github.com/eliottcassidy2000/math/blob/63ded7a836e0ae0efd283999c4fe4e4d01bcf065/research/euler-elliptic-five-erasure-26-even-overlap-gram-extension.md), but the cuts below also apply when one-overlaps are present.

## A two-edge path cannot have endpoints meeting zero or once

Let A and B both be disjoint from R, and suppose first that A and B meet once. The six remaining names occupy five disjoint parts: R (size 8), A-only (7), B-only (7), A∩B (1), and J outside all three (3). Their aggregate incidences in R,A,B are respectively 12−r,12−a,12−b with r,a,b nonnegative, since their six names meet each marked row at most twice. Write e for their incidence on A∩B. Their incidences in A-only, B-only and J are then 12−a−e, 12−b−e and 12+r+a+b+e, respectively.

For a lane of load d counting just these six names, choose(d,2)≥d−1 and choose(d,2)≥3d−6. Apply the first inequality in R, A-only and B-only, and the second in J. Even ignoring the contribution from A∩B, shared incidences among the six are at least

    4 + 5 + 5 + 18 + 2(r+a+b) + e ≥ 32.

That exceeds their pair ceiling 2 choose(6,2)=30. If A and B meet zero instead, the three disjoint pairs exhaust the deficit. Each of the six other names meets R,A,B twice, so each uses both lanes outside the disjoint union R∪A∪B. Those two lane columns would be identical, also impossible.

## Exclude three-edge stars and three-edge paths

If R has three disjoint neighbors A,B,C, the three neighbors meet pairwise twice. Their union lies on the 18 lanes outside R and has size 24−6+|A∩B∩C|. Hence their union is the entire outside, with zero triple intersection. Each of the five unmarked names uses six outside lanes and meets A,B,C twice each. Every outside lane belongs to at least one of those three, so the five unmarked names must avoid their six double-occupied lanes. They use 30 incidences on just the twelve single-occupied lanes. Convex balancing forces at least 24 shared pairs among those five names, exceeding their ceiling 20.

If four names form a three-edge disjointness path, the three nonconsecutive pairs meet twice. No site can carry three of the four names: any three vertices of a four-vertex path include a path edge. Their union therefore has size 32−6=26, with six double-occupied sites. Every other name meets these four names twice. Its eight lanes must all be single-occupied relative to the four, since the union fills the board and its incidence sum with the four is just eight. Consequently each nonconsecutive pair's two common lane columns are identical, a contradiction.

This is a local incidence exclusion, not a statement about rational elliptic rank.
