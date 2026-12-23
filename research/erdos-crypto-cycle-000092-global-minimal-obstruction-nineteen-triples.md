# A sharp global obstruction threshold: every family of at most 18 triangle types admits a selector

Cycle 159/223, 000092 opening title only, independent finite combinatorics. Complete the [six-incidence theorem](https://github.com/eliottcassidy2000/math/commit/ff6833e14e8a1a61b3de640a3117f5ce6c662a52). **For every finite family H of at most 18 prescribed triples of palette colors, there exists a red/blue pair coloring with no monochromatic triple in H. The bound 18 is sharp**, because K6 minus one triple is not selector-colorable. This is an unconditional family for Erdős #151 (any graph with a proper coloring using at most 18 actual triangle color-types), not the unrestricted conjecture.

## Reduction
Take a minimally nonselector family of at most18 types. Every active color has degree at least6, every active color-pair has codegree at least2 (if an edge-variable occurs only once, delete that clause and choose its color last). By 091 at least one active color has degree >=7, so 3t>=6v+1, giving v<=8. For v<=6, any pair of distinct missing triples in K6 permits a selector by the prior exact 190-pair atlas; embed palettes of smaller size in K6. It remains v7 and8.

At v7 a degree6 or7 vertex exists (average <=54/7<8). Its link on other six colors cannot have degree-one vertices by minimality. There are exactly 14 such link graph types with 6 or7 edges and all positive degrees>=2 (complete finite census below). Fix link up to permutation. For each complement-normalized edge coloring of K6 (16384), test if it extends to all triples involving the marked vertex; this is only 64 incident-spoke assignments, checked exactly. A base selector works iff its monochromatic base triples are all absent. Mark their bitmasks and propagate upwards by Boolean subset zeta. Thus the largest unmarked missing-base set gives the minimum possible nonselector triangle count for the fixed link. Only four links can fail at all; every such failure requires >=24 total types, contradiction to18.

At v8 at least two vertices have degree6 (average <=54/8<7, and if only one has6, sum>=55). Their links each have six edges and are K4 or bowtie by 091. Fix one marked link on seven vertices, with the second marked vertex at its distinguished role: five possibilities (K4 absent/present, bowtie absent/center/leaf). Their shared triangles vwx must match exactly. Enumerate the second link consistent with this and quotient by the stabilizer of first link fixing second mark, giving **39 ordered pair fixtures**. For each base K6 edge coloring, test joint extension to both marked vertices, not just independent extension. Enumerate 64 choices for each incident bank and two shared-edge colors; the shared triples prohibit both spoke bits equal to the shared edge color. Then use the same zeta closure on base triples. Only33 fixtures can fail, all require >=27 total types. This excludes v8. Together the structural reduction and exact finite certificate prove the sharp global threshold.

## Replay details
Number pairs lexicographically, triangles lexicographically. Let link edge masks on K6 (v7) or K7 (v8, other distinguished color index6), base coloring normalized with last K6 edge bit zero. Algorithm:
- Enumerate masks of link size6 or7 on K6, skip any degree1, remove all vertex-permuted masks; these 14 exhaust v7.
- Construct all K4 and bowtie links on seven vertices (35 K4s and 315 bowties, total350). A bowtie is a center, four other names, and a perfect matching of the four, plus the center's four edges. Group first link by six-name permutations fixing name6. For each first rep, group second links with identical neighbor set of name6 by first rep's stabilizer. These are the 39 fixtures.
- For base edge masks g=0..16383, compute 20-bit mono mask B. For each link, retain the subset of spoke assignments avoiding both endpoints equal to color g_xy on every link edge xy not involving the other marked color. In pair cases require there exist one assignment x in first bank, one y in second, and c=0 or1 with: if c=1 then (x&y&S)==0, if c=0 then ((~x)&(~y)&S)==0, where S is the common neighbor set of name6. This is an exact shared triangle check.
- If extension exists, set feasible[B]=1. Boolean upward closure for bit b=0..19: for each mask M containing b, feasible[M]|=feasible[M xor (1<<b)]. Max popcount of a still-zero mask is the exact largest infeasible missing bank. If none, fixture always extends; otherwise min total types = (link union size)+20-max. All steps use integer masks.

v7 finite link masks: mask, edges, nonextendable base colorings, max infeasible base holes, min total types:
- 238, 6, 0, none, always
- 239, 7, 0, none, always
- 615, 6, 1536, 2, 24
- 655, 6, 512, 2, 24
- 685, 6, 0, none, always
- 687, 7, 768, 3, 24
- 750, 7, 0, none, always
- 926, 7, 0, none, always
- 956, 7, 0, none, always
- 1880, 6, 0, none, always
- 1881, 7, 0, none, always
- 1884, 7, 0, none, always
- 5905, 6, 0, none, always
- 5907, 7, 256, 1, 26
v8 first/second masks, common-neighbor bitmask, nonextendable base colorings, max holes, min total:
- 2247, 2247, 0, 1536, 2, 30
- 2247, 39177, 0, 2048, 2, 30
- 2247, 4427, 0, 2880, 2, 30
- 2247, 39045, 0, 1920, 2, 30
- 2247, 274961, 0, 2000, 2, 30
- 2247, 262937, 0, 2928, 2, 30
- 2247, 274499, 0, 1984, 2, 30
- 2247, 12874, 0, 1984, 2, 30
- 39177, 2247, 0, 2048, 2, 30
- 39177, 39177, 0, 512, 2, 30
- 39177, 37258, 0, 1024, 4, 28
- 39177, 76305, 0, 992, 3, 29
- 39177, 74386, 0, 1008, 2, 30
- 39177, 4427, 0, 1920, 2, 30
- 39177, 39045, 0, 1024, 4, 28
- 39177, 35206, 0, 960, 3, 29
- 39177, 274961, 0, 1024, 3, 29
- 39177, 271122, 0, 1008, 2, 30
- 39177, 8787, 0, 2000, 2, 30
- 39177, 75909, 0, 1024, 3, 29
- 39177, 68230, 0, 1008, 2, 30
- 39177, 274697, 0, 896, 3, 29
- 39177, 267018, 0, 1024, 4, 28
- 39177, 262937, 0, 1984, 2, 30
- 39177, 274499, 0, 992, 2, 30
- 39177, 12874, 0, 992, 2, 30
- 39177, 274458, 0, 1984, 2, 30
- 39177, 262979, 0, 992, 2, 30
- 39177, 9033, 0, 1024, 4, 28
- 39177, 4945, 0, 960, 2, 30
- 150561, 150561, 15, 0, none, always
- 150561, 148642, 15, 0, none, always
- 17507, 17507, 7, 0, none, always
- 149637, 149637, 12, 2048, 3, 27
- 149637, 149571, 12, 0, none, always
- 149637, 182284, 12, 512, 1, 29
- 149637, 153610, 12, 0, none, always
- 149637, 509952, 12, 256, 1, 29
- 149637, 423936, 12, 0, none, always

Counts exclude irrelevant isolated colors and do not assume that every allowed triple is realized by a particular graph; any actual proper-color palette satisfies the theorem. The 18 threshold is optimal for uniform selectors even though the underlying #151 could hold by a nonuniform method beyond it.

Archive roots: [Hadamard common-three-page named compatibility](https://github.com/eliottcassidy2000/math/commit/0d2c808282a9be169f477969b1f1a7ebda45c520), [open Petersen collar / local-to-global finite bound](https://github.com/eliottcassidy2000/math/commit/b1ea81eff3fad0b585680e3c2e1253064eafeb46), [November two-port kernels](https://github.com/eliottcassidy2000/math/commit/48b8a901460a95312afa998932aacd361600f078). The two boundaries are glued by the actual shared edge rather than by independent feasibility; this is the precise joint-register mechanism requested across earlier research. No general #151 proof claimed.
