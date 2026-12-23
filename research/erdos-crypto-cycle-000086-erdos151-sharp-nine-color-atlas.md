# Erdős #151: exact sharp nine-color 12-hole selector atlas

Cycle 153/223, 000086 title only, independent graph combinatorics. Extend [061 eight-color atlas](https://github.com/eliottcassidy2000/math/commit/3740bc8a36fe68e2311865b64c5f1cb0bdb0f825), [065 full fibre theorem](https://github.com/eliottcassidy2000/math/commit/a8eeae2d176315b1e54cdc5df8604afa770c3e9a) and [066 exceptions](https://github.com/eliottcassidy2000/math/commit/f2cced26acd70292cd44cc1ece6ee00b4469d137).

A red/blue K9 edge coloring has at least 12 monochromatic triangles, equality iff red graph 4-regular: mixed triangles = 1/2 sum_i d_i(8-d_i)<=72, total84. There are precisely **10 isomorphism types of sharp banks, 476,490 labeled banks, 512,190 labeled complement-normalized selectors**. For a proper nine-coloring with exactly 12 absent triangle color types, a uniform color-pair selector exists iff the 12 holes form one of the ten listed banks. Bank containment suffices with more holes, but is not a full larger-hole atlas. As in 061 this is a sufficient subclass of #151, not the unrestricted conjecture.

## Exact fiber and two-four-cycle law
A regular red graph has no neutral edges (changing one creates nonregular degrees, hence more mono triples). By 065–066, modulo complement every nonexceptional fiber is a cube of disjoint discordant C4 switches. A discordant C4 induces a red P4; each outside vertex sees the opposite pair joined by red diagonal or the opposite blue pair in red, exactly two red contacts. The former pair has induced red degree2, the latter1. Regularity requires exactly two of the five outsiders to choose the former, three the latter. The outside five induce a 2-regular graph, necessarily C5. Count all marked blocks: C(9,4)*12*C(5,2)*12=181,440 colored graphs with one designated block.

Two disjoint blocks use eight vertices. Cross contacts form a checkerboard between the opposite-pair partitions, with two choices; each vertex contributes two red cross edges. The leftover vertex must choose the blue-diagonal pair on both sides in red, and so has red degree4 too. Count unordered pairs of blocks: C(9,4)C(5,4)/2 *12^2*2=90,720 colored graphs. Since distinct discordant blocks disjoint, no third possible. Twice this equals the entire marked count. **There is never exactly one discordant block in a sharp nine-color coloring.** All such fibers have size4. The two checkerboard orientations are exchanged by global complement, proving just one unlabeled size4 bank.

The exceptional AG(2,3) bank has 9!/432=840 labeled copies and three normalized states each. It is sharp because its 12 lines are exactly the mono bank; neither of its nontrivial same-bank differences is sparse. All other banks have a single normalized selector. The labeled 4-regular graph count is 1,024,380 (exact degree recursion below). Hence normalized counts 512,190; four-state banks 90,720/(2*4)=11,340; exceptional 840; singleton 512,190-45,360-2,520=464,310. Sum 476,490.

## Complete atlas and independent Burnside
Every selector pair of a given bank is related by named relabel and global complement by 064–066. Therefore bank isomorphism types correspond exactly to red 4-regular graph types up to complement. Burnside over S9 x C2 gives sums 5,806,080 (ordinary) and 1,451,520 (twisted), i.e. 16 ordinary graph types, four self-complementary, ten up to complement. Nonzero permutation-type contributions (ordinary fix, twisted fix, conjugacy class size):
- 1+1+1+1+1+1+1+1+1: 1024380, 0, 1
- 1+1+1+1+1+1+1+2: 8820, 0, 36
- 1+1+1+1+1+2+2: 1140, 0, 378
- 1+1+1+2+2+2: 492, 0, 1260
- 1+2+2+2+2: 2220, 0, 945
- 1+2+2+4: 24, 0, 11340
- 1+4+4: 28, 96, 11340
- 1+8: 0, 8, 45360
- 3+3+3: 108, 0, 2240
- 3+6: 12, 0, 20160
- 9: 6, 0, 40320
Compute ordinary fixed graphs by choosing whole edge orbits; degree contributions to each vertex cycle equal edge-endpoint count divided by cycle length, then target four. For complement-twisted permutations every edge orbit must have even length, with one of two alternating patterns; check every named degree. For identity use the degree recursion count(d): select a highest-degree vertex, choose its required neighbors by remaining degree classes weighted by binomial multiplicities, decrement them, and recur; 27 memoized sorted degree states suffice for d=(4^9).

Independent complete labeled recursion (process vertices in order, choose required remaining neighbors, prune impossible degree) generated exactly 1,024,380 masks. For each unclassified mask enumerate all 9! named permutations and both colors and remove the orbit; this gives exactly the following ten representatives. Each row: mono triples; labeled graph orbit including complement; normalized selectors per labeled bank; labeled banks; bank automorphisms.
- 1: 012 013 014 023 123 246 345 478 567 568 578 678; 45360; 1; 22680; 16.
- 2: 012 013 014 056 156 234 237 238 456 478 578 678; 11340; 1; 5670; 64.
- 3: 012 013 014 056 156 234 238 247 357 468 578 678; 181440; 1; 90720; 4.
- 4: 012 013 023 056 123 147 247 356 458 468 578 678; 90720; 4; 11340; 32.
- 5: 012 013 024 056 125 147 238 345 367 468 578 678; 60480; 1; 30240; 12.
- 6: 012 013 024 056 135 147 238 246 357 468 578 678; 40320; 1; 20160; 18.
- 7: 012 013 024 057 135 146 238 257 346 478 568 678; 362880; 1; 181440; 2.
- 8: 012 013 024 067 146 167 235 238 345 478 568 578; 181440; 1; 90720; 4.
- 9: 012 013 056 078 146 178 234 235 267 368 457 458; 45360; 1; 22680; 16.
- 10: 012 034 058 067 138 147 156 236 245 278 357 468; 5040; 3; 840; 432.

Archive roots: [March Burnside metagraph edge count](https://github.com/eliottcassidy2000/math/commit/bdb1566fa8436f4d06c814df65fd219b96a05b0c), [ninefold Paley flag checks](https://github.com/eliottcassidy2000/math/commit/65581ae10d60b2f1dcb7341e3909fc4cfd20cac5), [Petersen three-deletion endpoint trades](https://github.com/eliottcassidy2000/math/commit/a8aa4e06d968a0afb8444e7bb8de56e2d473de4e). These motivate orbit accounting, the exceptional affine bank, and the paired physical deletion/switch mechanism respectively. Nine-color atlas established; no full open Erdős proof claimed.
