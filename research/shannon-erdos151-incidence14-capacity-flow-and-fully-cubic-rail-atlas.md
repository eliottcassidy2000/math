# Incidence fourteen: high-page capacity flow and fully-cubic rail catalog
2026-12-23. The triangle-free 13 theorem has been closed ([proof](https://github.com/eliottcassidy2000/math/commit/0687a42b207936ce27068d861e030a990da86662)); this is a new sufficient general class and an exact atlas for the next rung, not a claim of full fourteen or unrestricted Erdős #151.

## Exact capacity-flow transfer, with positive high connectivity
Take a finite allowed triangle palette; light means codegree <=2, cubic means 3, higher means >=4. Work in units of 1/6. Give every cubic occurrence 2 units. For higher pair e give every occurrence with at least one other heavy companion ONE baseline unit, and every occurrence with two light companions zero. Let C(e)=6 minus its baseline total. Require C(e)>=0.

The additional demand of each face is:
- an all-heavy literal triangle containing j higher pairs: j additional units, distributable among those j pairs (cubic pairs already pay 2 each, high baseline pays 1 each);
- a leaf triangle with two higher pairs and one light: one additional unit, distributable between the two higher pairs.
- a leaf with one higher and one cubic: no extra (already 3 units); with two cubic, already 4.

This is a capacitated integral bipartite flow. A feasible bank exists iff for each subset S of higher pair names the sum of extra demands of faces all of whose higher participants lie in S does not exceed sum_{e in S} C(e). Necessity obvious; sufficiency is the max-flow/min-cut theorem (face nodes with demands, infinite edges to participants, capacities C at pair nodes). Every component of the graph on high pairs sharing one demand face has a fixed total slack = sum C minus all demands in it. **If every such component has strictly positive total slack, then the entire palette has a selector.** This includes isolated high pairs (singleton resources allowed).

Proof: use exact light-tree contraction and the positive-only strengthening as in incidence13. Literal row mass >=1; any nontrivial tree has two leaves each >=1/2. A tight Hall family requires saturated columns and every positive incidence present in tight rows. When two higher pairs share a resource face they both have positive occurrence cost, so membership propagates across the full face-component. Strict total slack makes this impossible for any higher pair in a tight family. Remaining tight variables cubic, and equality requires literal physical triangles (two cubic leaves each cost 2/3). Solve by cubic Heawood and strict Hall; then reverse light elimination. This does not require bounded host incidence. It refines the static affine price because high-high leaf refund can move across a whole component without losing positive named incidence. In the special case t_sum<=6 for every higher pair and no all-heavy face has two higher participants, set t_sum to number of heavy companions over its pages. The extra surcharge on each high-high leaf is exactly one unit of orientation demand after the base 1/6 per companion; each pair has 6−t_sum capacity. Orient these leaf edges into payers. General demand flow also handles high-high literals.

## Incidence-14 fully-cubic rooted ports (degree 4)
A degree-four port x with all four neighbors cubic has independent W and a 12-edge incident-neighbor bank, hence exactly 2 edges outside W for an adverse link with at most14 edges. The four W sites each choose two further neighbors in P, |P|<=6, with min P degree2, and two distinct P-P edges. Reject triangles and quotient by W permutations and P permutations. Full frozen-link extension checked as before by 1024-bit residual-sign banks on 16 W masks (two root colors tested).

Exactly 59 rooted charts / 19 adverse, broken down by |P|: 3:1/0, 4:19/7, 5:32/10, 6:7/2. Below code is |P|:sorted outside total degrees:sorted W two-subset masks:sorted P-P masks. Last field lists fully-cubic degree-four ports with root numbered 0, W 1..4, P starting from 5. The catalog shows at most two such ports. If two, their cubic mate sets overlap in either exactly FOUR (types0,9) or exactly TWO (type6), never three. Consequently doubly-fully-cubic actual pair graph is paths/cycles, and interior mate marks are either identical or change TWO sites at once (contrast incidence13 change at most one). A constant mate run has <=9 distinct vertices because each mate's link has 28 degree incidences and each run vertex uses three. A 19x19 independent two-anchor feasibility audit leaves 275 ordered type pairs with some incompatible frozen traces; the other 86 pairs extend universally. The atlas is a named frontier, not a global obstruction proof.
```
0 | 4:4422:3,3,5,9:6,10 | 4,3,3,3,3,4,4,2,2 | 0,5
1 | 4:4422:3,3,5,10:6,9 | 4,3,3,3,3,4,4,2,2 | 0
2 | 4:4332:3,3,5,12:6,9 | 4,3,3,3,3,4,3,3,2 | 0
3 | 4:4332:3,3,6,12:5,9 | 4,3,3,3,3,4,3,3,2 | 0
4 | 4:3333:3,3,12,12:5,10 | 4,3,3,3,3,3,3,3,3 | 0
5 | 4:3333:3,5,10,12:6,9 | 4,3,3,3,3,3,3,3,3 | 0
6 | 4:4332:6,6,9,9:3,5 | 4,3,3,3,3,4,3,3,2 | 0,5
7 | 5:42222:10,12,17,17:3,5 | 4,3,3,3,3,4,2,2,2,2 | 0
8 | 5:33222:3,3,12,20:10,17 | 4,3,3,3,3,3,3,2,2,2 | 0
9 | 5:42222:3,5,9,17:10,20 | 4,3,3,3,3,4,2,2,2,2 | 0,5
10 | 5:42222:3,5,10,17:9,20 | 4,3,3,3,3,4,2,2,2,2 | 0
11 | 5:33222:3,5,10,17:12,18 | 4,3,3,3,3,3,3,2,2,2 | 0
12 | 5:42222:3,10,17,20:5,9 | 4,3,3,3,3,4,2,2,2,2 | 0
13 | 5:33222:3,10,12,17:5,18 | 4,3,3,3,3,3,3,2,2,2 | 0
14 | 5:33222:5,10,10,17:3,20 | 4,3,3,3,3,3,3,2,2,2 | 0
15 | 5:33222:5,10,17,18:3,12 | 4,3,3,3,3,3,3,2,2,2 | 0
16 | 5:33222:5,10,17,18:6,9 | 4,3,3,3,3,3,3,2,2,2 | 0
17 | 6:222222:10,12,17,33:6,48 | 4,3,3,3,3,2,2,2,2,2,2 | 0
18 | 6:222222:10,12,17,33:18,36 | 4,3,3,3,3,2,2,2,2,2,2 | 0
```

## Other over-tariff root marks at 14
For d4 with neighbor degrees 4,3,3,2 the bank likewise uses 12 edges, so 2 outside edges. Rooted enumeration gives 140 charts, 42 adverse (P=4:22/5, P=5:101/32, P=6:17/5). Across the 42 adverse types the marked neighboring high port has respectively 1,2,3 heavy neighbors in 13,18,11 charts. These identify the competing high-high receiver cases for the flow.

For d4 with neighbor degrees 3,3,3,2 and exactly14 edges, there are 3 outside edges. Enumerate similarly, now rejecting triangles also within P. There are 235 rooted charts, 55 adverse (P=4:24/6, P=5:150/39, P=6:61/10). Exactly TWO adverse types allow two triple-cubic hot ports to share a light site, so the 13 veto is genuinely no longer automatic. For each of the two types the outside graph has four vertices, degrees 4,3,3,3. Their canonical records:
```
4:4333:3,5,10:1:6,9,12 | 0-1 0-2 0-3 0-4 1-5 1-6 2-5 2-7 3-6 3-8 4-5 5-8 6-7 7-8
4:4333:3,10,12:1:5,6,9 | 0-1 0-2 0-3 0-4 1-5 1-6 2-6 2-7 3-7 3-8 4-5 5-7 5-8 6-8
```
This is the precise first local shared-light failure and an actionable next synchronization target, not a proof that either occurs in a global nonselector.

Independent replay: enumerate sorted degree-compatible P and four W neighbor masks, choose two or three distinct P-P edges as prescribed, reject triangles or P degree <2. Canonicalize by sorting W masks within same required degree and taking lex minimum under degree-preserving P permutations. Given a candidate residual edge list E of size 10, construct F(M), the set of 10-bit frozen signings accepting some outside vertex assignment with W mask M. For each W/full assignment, each edge with equal endpoint bits forces its frozen bit to opposite color; mixed endpoints leave a free bit. OR its compatible frozen words into F(M). Test each of the 16 root-edge frozen masks R: union F(M) over M&R=0 or M|R=15 must be all 1024 words. A failure makes the link adverse. For pair chart use each family of feasible masks and all 4! relative W permutations; compatible iff some M,N have M&N=0 or M|N=15.

## Archive connections
- [Addresswise width dual cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/addresswise-width-dual-cover.md): compare the exact local budget and its dual on literal names, not anonymized shapes.
- [Catalan cactus cycle and odd-root phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cactus-cycle-closure-and-odd-root.md): a component reserve furnishes a global root, matching the strict high-component slack.
- [Affine offset bank active rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-offset-bank-active-rank.md): move reserve through a shared row but retain its physical charge.
- Hardy's prescribed receiver NP-completeness is a warning: our flow is applicable because the demand can be split in integer units without all-or-nothing color choices. The high-pair positivity is the ingredient that turns a solved budget into selector extension.
