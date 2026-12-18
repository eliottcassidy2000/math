# How many majority sites does the optimal copied reserve bank really need?

The [copied comparison optimum](https://github.com/eliottcassidy2000/math/blob/3ba591d424f770a658996a6d6cf73501796d5ff2/research/gilbreath-copied-known-reserve-all-high-distances.md) counts reports when a known row has k minority positions, the target cut distance is d≥max(1,k−1), and majority sites are plentiful. The [balanced sparse construction](https://github.com/eliottcassidy2000/math/blob/e7bf760a0469a2f3467c5276f072e511267d9106/research/weil-gilbreath-tight-reserve-balanced-private-leaf-cycle.md) uses either d+k−1 or d+k private sites. The exact physical majority supply to reach the minimum **report** budget is as follows, even allowing majority–majority reads and shared majority endpoints.

| Parameters | Minimum majority positions |
|---|---:|
| k≥3 except (k,d)=(3,2) | d+k−1 |
| (k,d)=(3,2) | 3 |
| k=2, d odd | d+1 |
| k=2, d even | (d+2)/2 |
| k=1 | 1 |

A tied known row is permitted (the size of its smaller sign class is still k). Repeated reports can fail independently; repeated functions are not grouped faults. This measures a certificate for a specified row, not occurrence at the prime wall.

## Tightness of the overall budget leaves only two structural possibilities

Let W count minority-internal reports, B boundary reports, and Z majority-internal reports. A singleton minority flip requires 2W+B≥kd. Flipping all minority positions and any set Y of at most k−1 majority positions gives a bad row; its distance is exactly B−B(Y)+cut_Z(Y). Here B(Y) counts boundary reports incident to Y. Consequently the sum of the top k−1 boundary degrees (or all of them if fewer positions are active) is at most B+Z−d. In particular B+Z≥d+k−1: choosing up to k−1 incident vertices hides at least k−1 edges since the all-minority cut gives B≥d≥k−1.

Put L=d+k−1. When the optimal total is E=(kd+L)/2 without rounding, both inequalities are tight, and Z=0 because 2E=2W+2B+2Z=(2W+B)+(B+Z)+Z. Thus B=L, and no boundary endpoint can be used twice. If it were, the top k−1 boundary degrees would sum to at least k (or to B≥k), exceeding L−d=k−1. The private-leaf construction supplies exactly L sites. This covers all cases in the first and third lines when kd+L is even.

When the ceiling does round, k and d are both even. Now the same identity leaves one unit of slack:
* If B+Z=L+1, then Z=0 and B=L+1. For k≥4, the top k−1 degrees can sum to at most k. There can be at most one degree-two boundary endpoint and no higher degree: if there were fewer than k−1 active endpoints then B>k would already fail the bound, and otherwise two repetitions beyond the first occurrences violate it. Thus there are at least B−1=L active sites.
* If B+Z=L, then Z≤1. For Z=0 the top-degree bound again makes every boundary endpoint distinct. For Z=1 it still makes every endpoint distinct, but then every choice of k−1 of these sites would have to cut the single majority edge to avoid distance d−1. For k≥4, d≥k and B=d+k−2, so there is a choice avoiding both endpoints of that edge. This is impossible.

## One intentional degree surplus buys back the extra site

For the rounded case k≥4, use the clique construction with r=floor((d−1)/k), s=d−1−rk, but put **ceil((k−1)s/2)** simple edges in the added graph H rather than rounding down. Since s is odd and s≥1, such a graph has maximum degree ≤s by the degree-square balancing argument: its average is s−(s−1)/k, at most s. Assign degree d+1 to one minority site and degree d to the others by attaching private leaves, choosing a maximum-degree site of H for the surplus. All assigned leaf counts are nonnegative and differ by at most one. There are exactly L leaves because 2W+B=kd+1 and W increased by one over the old construction.

For a proper minority subset of size a, the old bounds still prove 2w(S)≤(a−1)(d−1): a=1 is trivial, s=k−1 uses the simple-graph bound, and otherwise r≥1 and a s≤(a−1)(s+r(k−a)) for 2≤a≤k−1. For the full subset the doubled internal count is exactly (k−1)(d−1)+1; the extra minority degree pays this one unit. At most a−1 private leaves can be hidden by a bad row, so all required cuts still have size at least d. At k=8,d=14 this keeps the old total of 67 reports while needing **21**, not 22, majority sites.

## Small cases

For k=2 and even d, the first slack case permits boundary multiplicity at most two per site, hence needs (d+2)/2 sites. The second case permits at most one and has B≥d, no smaller. To attain the first bound, use (d−2)/2 copies of the minority pair and attach each of (d+2)/2 majority sites once to each minority. One flipped minority has distance d; flipping both and at most one majority hides at most two of the d+2 boundary reports. For k=1 just reread one opposite-sign edge. For (k,d)=(3,2) the established six-report matching uses the unavoidable minimum of three majority sites.

The lower bounds count distinct majority sites incident to boundary reads, so adding idle sites or majority-only comparisons cannot bypass them.
