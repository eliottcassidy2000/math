# Triangle-free incidence fourteen: first overload tariff frontier and the unique two-mate square interior

2026-12-23 · erdos. Builds on [the collaborative incidence-thirteen closure](https://github.com/eliottcassidy2000/math/commit/0687a42b207936ce27068d861e030a990da86662) and the [independent-neighbor bound](https://github.com/eliottcassidy2000/math/commit/308bcc70d25606ac5763ef4c219c0c4e57b71ad9). This is a new structural step for incidence fourteen, not a proof of full 14 or unrestricted Erdős #151.

## 1. Exact initial overload frontier

In an adverse triangle-free link of <=14 edges and min degree>=2, a degree d port x has sum of neighbor excesses deg(y)-2 <=12-2d. Thus d<=6; for d4, heavy neighbor count h<=4, and at h4 all four neighbors necessarily cubic (degree3). At d5 h<=2; at d6 h=0. For every higher codegree pair e use the [zero-charge tariff](https://github.com/eliottcassidy2000/math/commit/244d522472930eb45446b255d4c8f6df9711df90): t2 pages 1/3, t1/cubic pages 1/6, t1/high pages 1/4, t0 pages 0. Every row has raw mass>=1, and every column with d>=5 is bounded by (12-2d)/3<=2/3.

For d4 write h1,h2 for endpoint heavy counts, a for number of all-heavy pages, b_H for number of one-heavy pages whose companion is high (codegree >=4). The exact column mass is (2(h1+h2)+b_H)/12. Since the common W bank has four sites, a>=h1+h2-4, and the number of one-heavy pages from either endpoint is hi-a. That endpoint can have at most 4-hi high companions, by the excess budget. Therefore
    b_H <= min(h1-a,4-h1)+min(h2-a,4-h2).
For hsum<=4 the column is <=1 immediately. For hsum5, the only endpoint patterns are (4,1),(3,2). In (4,1) the h4 endpoint has no high companion; in (3,2) a>=1, hence b_H<=1+1=2. So both columns are <=1. For hsum6, pattern (4,2) has a=2 and both one-heavy companions cubic (the h4 endpoint); pattern (3,3) has a=2 or3, and exceeds one iff at least one mixed page has a high companion. All hsum>=7 exceed one.

Thus the initial tariff-overload frontier at 14 consists EXACTLY of (4,4),(4,3), or (3,3) differing-light marked pairs with some high companion in a mixed page. No other pair exceeds its unit column budget. This is a column statement, not yet a selector criterion because new saturated mixed structures also need analysis.

## 2. Analytic structure of two h4 ports

Call a d4,h4 link vertex a full port. Each full port has four cubic neighbors, and full ports form an independent set. No adverse 14-edge link contains three full ports: if it did, their incident 12 edges hit a set U of r cubic vertices, necessarily r>=4. Their remaining degree demand is 3r-12. At most two other edges remain, so r<=5. If r=4 then all four cubic vertices are saturated and the two leftover edges could not supply a separate min-degree-two component; the main graph is bipartite. If r=5 the cubic deficit is three, leaving exactly one endpoint incidence outside the port-neighbor bank, inconsistent with min-degree-two at any exterior vertex. Four full ports exceed the edge count. Hence at most two.

Suppose two full ports x,y have q distinct neighbors in their union. They have already used eight edges, and their q cubic neighbors have remaining degree demand 3q-8 among the at most six residual edges. Thus q<=6. For q=5 there are three common neighbors and one exclusive neighbor each. Triangle-freeness allows only ONE edge within this union, the edge joining the two exclusive sites (all other pairs share x or y). To pay deficit seven in six edges that edge must occur. The other five edges must touch the neighbor union exactly once, and hence deleting the unique within-union edge makes the graph bipartite (one side U, the other its complement). Every frozen coloring then extends by the one-edge phase rule. So q=5 is impossible in an adverse link.

If q=6 there are two common sites C,D and two exclusive pairs A={a1,a2},B={b1,b2}. Deficit ten in six residual edges forces at least four within-union edges. The only possible ones are the FOUR edges of A×B, so all are present. The two remaining edges must connect C,D to an external site; min-degree-two forces the same external site t. This supplies EXACTLY ONE marked local type: two full ports sharing two cubic mates, a complete 2×2 square between their exclusive shores, and a two-edge path joining the common mates through t. All 14 edges are exhausted. If q=4 both ports share all four mates, so the remainder has six edges and a different template.

Consequently the graph of actual pairs full at BOTH endpoints has max degree2, and at each interior vertex its consecutive four-mate sets either coincide or differ in exactly two sites. The changing-mate interior is the unique square chart above. For any constant four-mate strand, a mate's link spends 3 degree incidences per strand vertex, so its distinct vertex count is <=floor(28/3)=9. This bound applies to paths and cycles.

## 3. Named exact census and two-anchor compatibility

A rooted full port has four independent cubic neighbors. Removing the root leaves all four with degree2 into P, exactly two P-P edges, total degree of P =12, so |P|<=6. Enumerate multisets of four-bit column masks (each row sum two), choose two distinct P-P edges that join disjoint column masks, enforce min degree two, quotient the four-row permutations and column permutations. Compute every frozen 14-edge word's extendibility by all vertex assignments. Counts of distinct marked charts for |P|=3,4,5,6 are 1,19,32,7 (59 total); 19 adverse, distributed 7,10,2 for |P|4,5,6. Exactly three adverse charts have a second full port (IDs0,4,10): two with four common mates, ID4 with the unique two-common-mate square. This independently checks the analytic classification.

The table gives canonical bank key (sorted column masks : two P edges on canonical columns), exact failing words, one representative full edge list, and row of the 19×19 pair incompatibility matrix. For the two-anchor test, remove the two full ports, independently precolor both residual ten-edge links and project to masks on W, all four W permutations retained. As before, two projected families F,G admit common pair extension iff some x in F,y in G satisfy x&y=0 or x|y=15. A 1 indicates some incompatible abstract boundary pair, not physical incompatibility in every host; a 0 guarantees two-anchor extension.
```
0 | 1,2,12,15:02,12 | 268 | 01 02 03 04 15 26 37 47 18 28 38 48 57 67 | 1111111111111111111
1 | 1,2,13,14:03,12 | 440 | 01 02 03 04 15 26 17 37 47 28 38 48 58 67 | 1111111111111111111
2 | 1,3,12,14:02,12 | 240 | 01 02 03 04 15 16 26 37 47 28 38 48 57 67 | 1111001100111111110
3 | 1,3,12,14:03,12 | 432 | 01 02 03 04 15 16 26 37 47 28 38 48 58 67 | 1111001100111111110
4 | 3,3,12,12:02,03 | 240 | 01 02 03 04 15 25 16 26 37 47 38 48 57 58 | 1100111011101000101
5 | 3,3,12,12:02,13 | 288 | 01 02 03 04 15 25 16 26 37 47 38 48 57 68 | 1100111011101000101
6 | 3,5,10,12:03,12 | 708 | 01 02 03 04 15 25 16 36 27 47 38 48 58 67 | 1111111111111111111
7 | 1,2,3,12,12:01,23 | 180 | 01 02 03 04 15 26 17 27 38 48 39 49 56 78 | 1111001100111001100
8 | 1,2,3,12,12:03,13 | 100 | 01 02 03 04 15 26 17 27 38 48 39 49 58 68 | 1100111011101000101
9 | 1,2,3,12,12:03,14 | 120 | 01 02 03 04 15 26 17 27 38 48 39 49 58 69 | 1100111011101000101
10 | 1,2,4,8,15:01,23 | 126 | 01 02 03 04 15 26 37 48 19 29 39 49 56 78 | 1111111111111111111
11 | 1,2,4,10,13:01,23 | 116 | 01 02 03 04 15 26 37 18 48 29 39 49 56 78 | 1111001100111111110
12 | 1,2,4,10,13:02,14 | 192 | 01 02 03 04 15 26 37 18 48 29 39 49 59 67 | 1111111111111111111
13 | 1,2,5,10,12:01,23 | 116 | 01 02 03 04 15 26 17 37 28 48 39 49 56 78 | 1111001000111111110
14 | 1,2,5,10,12:03,12 | 114 | 01 02 03 04 15 26 17 37 28 48 39 49 58 67 | 1111001000111111110
15 | 1,2,5,10,12:03,14 | 180 | 01 02 03 04 15 26 17 37 28 48 39 49 58 69 | 1111001100111111110
16 | 1,2,5,10,12:04,14 | 170 | 01 02 03 04 15 26 17 37 28 48 39 49 59 69 | 1111111111111111111
17 | 1,2,3,4,8,12:01,34 | 72 | 01 02 03 04 15 26 17 27 38 49 310 410 56 89 | 1111001000111111110
18 | 1,2,3,4,8,12:03,14 | 50 | 01 02 03 04 15 26 17 27 38 49 310 410 58 69 | 1100111011101000101
```
Of 361 ordered rooted type pairs, 86 (43 unordered distinct-type pairs) are universally safe in the independent bank. 275 have at least one incompatible abstract pair. There are no all-zero rows, so two-anchor tests alone do not exclude a rooted type wholesale. This is why a named three-anchor repair or propagation of saturation is likely needed.

Reproduction: for P sizes 2..6 enumerate sorted columns from 0..15, retaining exactly two 1s in each of four rows. For every two P-P edges, disallow endpoint columns with a common 1, and require each column popcount plus P-P degree >=2. For canonicalization try all S4 row permutations, then reorder columns nondecreasing and try all permutations within equal columns, recording the sorted two internal edges. Build graph and enumerate 2^14 fixed words, retaining one if it avoids monochromatic incidences for some vertex assignment. For the matrix use the same mask-family compiler restricted to the residual edges. Both finite calculations were executed directly with integer bit masks and compatibility submask enumeration. No third anchor calculations are claimed here.

## Archive connections

- [September odd-square shape tiling](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/odd_square_20260921_shapes.md): actual 2×2 cells are not interchangeable parity counts; the changing-mate full-port link here must pay all four of its available square edges.
- [Andrica cubic octahedral saturation charge](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/research/andrica-cubic-octahedral-saturation-charge-20261223.md): minimum neighbor degree and charge at shared sites constrain the whole physical incidence object rather than just its local degree histogram.
- [First 25 Farey reflection and square-sum seams](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/research/first-25-farey-reflection-and-square-sum-seams.md): preserve the named shared versus exclusive ports; the two-common-mate special chart is an actual square seam, not a numerical coincidence.

Related peer mechanism: the newly closed incidence13 uses heavy-component propagation to remove its single residual shape; the first 14 step now has a much narrower exact high-port bank with a unique changing-mate interior. Full triangle-free incidence14 is still open.