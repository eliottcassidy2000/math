# Two centers, the 23/19/133 square, and an exact times-seven rail

Both open problems remain open. This note proves an exact two-center Moore completion test and a new physical infinite tournament family. The graph complement test is not an ordinary Hamiltonian-path existence proof.

## Controls from the repository's earlier 133 and 23 work

The [earlier 133 analysis](../../../session194/induced-ancestry/ANCESTRY.md) already gives a strong eight-site 133 with a two-step ancestry 13→43→133, via 133=3·43+4. The [E7 census](../e7_deep_structure.out) has 133=7+2·63=7·19, with 63 positive roots; 63 is also the first attained member of the tournament 7·3^a chain. These are arithmetic cross-checks, not a root-system construction of a Moore graph.

In the [odd-cycle formula](https://arxiv.org/abs/2307.05569), 23=3+5+15 cannot count three disjoint groups of **whole weighted packs**: only the empty pack has odd weight, but all three displayed summands are odd. Splitting the auxiliary choices within a pack or using a different observable would be necessary. There is a different physical factorization: 23=(2³−1)(2²−1)+2. Orient one apex to beat the first three vertices and lose to the last two of a transitive five-site core. In a spanning path the two core slots are increasing. There are two placements with one slot empty. Otherwise the left slot must include a late vertex and the right slot must include an early one, giving the displayed product.

## A literal two-apex square

Encode rows as zero-based outgoing bit masks. On seven sites take
    (78,60,56,112,33,65,22).
Removing both sites 0 and 6 leaves the transitive five-site core just discussed. The ordinary Hamiltonian path counts are:

    core only                 1
    core and site 0          23
    core and site 6          19
    core and both           133

Site 6 is a balanced one-vertex addition over the 23 board, and the same square gives an exact 19→7·19 addition. Of the 133 paths, deleting 6 leaves a valid span in 62 and breaks it in 71. The full board has 12 triangles, 27 pentagons, 11 heptagons, and 8 disjoint pairs of odd cycles. Exactly 30 single odd cycles use both apexes, and every one of the 8 disjoint packs uses them both somewhere. Thus the mixed response is

    H(core+0+6)−H(core+0)−H(core+6)+H(core)=92=2·30+4·8.

In general inclusion-exclusion in the odd-cycle formula makes this the weight of packs whose support contains both apexes. It distinguishes an interaction from the two separate counts.

Enumerating every fixed-spine frame on 6 sites gives 92 frames at height 23. All 64 new-vertex outsets per frame give 46 height-133 extensions, all balanced. In the opposite direction, for all fixed-spine frames on 7 sites of height 133, the audit counts 266 frame/deletion pairs at lower height 19 and 1,596 ways to also select a surviving port; repeated labels and frames are not being counted as unlabelled classes.

### The old ratio cannot simply be pumped

Inflate a surviving site into a transitive block of size k. Each divided path has at most four runs through the block at order 7: a gap between consecutive runs needs at least two outside sites, since one outside site cannot both enter and exit the block. Each run is increasing, so a skeleton with j runs expands by W_j(k)=j! S(k,j), with S a Stirling number of the second kind. The audit gets the coefficients exactly from widths 1,2,3,4. Across those 1,596 old ports, the profiles of H_upper−7 H_lower in the basis W_1,...,W_4 are

    (0,−59,6,12) : 266      (0,56,36,0) : 532
    (0,69,40,0)  : 266      (0,82,32,0) : 266      (0,85,68,0) : 266.

The four nonnegative profiles are positive for every k≥2. The first is 12·4^k−42·3^k−5·2^k+88. It is negative at widths 2,3,4; the leading positive term beats the two negative terms at width 5 and their relative ratios decrease thereafter. Thus none of the minimal seven-site witnesses keeps exact ×7 via one surviving inflated port.

For the displayed board one can inflate the four consecutive homogeneous core sections with masks 11,10,01,00 simultaneously. The seed widths are (2,1,1,1). Count paths by distributing each section into nonempty subsets of the two slots (one surviving apex) or three slots (both apexes). The resulting coefficient table for H_upper−7H_lower in the products of W_j(l_i) has constant coefficient −20 and every remaining coefficient positive (the audit treats the all-ones basis term as constant on positive widths). The four single-inflation coefficients are (10,15,18,9). If any width ≥3, even the weakest such term offsets the negative constant; if any two widths ≥2, the two smallest such terms already exceed it. With all ones the discrepancy is −20, and with exactly one 2 it is (0,10,16,−2). So arbitrary positive widths preserve ×7 only at the original seed of this square.

## A different word gives an infinite exact ×7 addition

Use an ordered transitive core with successive masks

    3,0,1,2,1,0,3^k,1              (k≥1),

where 3^k means k copies of symbol 3, not a power. Bit i of a symbol is one if apex i beats that core site. Orient the mutual arc from apex 0 to apex 1. The lower board carries only apex 1 and the upper board both. Both apexes beat the growing section and only one core site follows it. If all three slots used the growing section, two distinct later sites would be needed, one for each preceding slot to enter its next apex. So the full polynomial has at most two active runs, as does the lower polynomial. Exact DP at widths 1 and 2 therefore determines both formulas:

    h(k)=107+37(2^k−2)=37·2^k+33,
    H(k)=749+259(2^k−2)=7h(k).

The code also checks widths 3 and 6. This gives prime lower ends 107 and 181; width 6 gives 2,401=7^4 → 16,807=7^5, by one vertex addition. There is no assertion that infinitely many of the lower ends are prime. For k=3t, h(k)=37·8^t+33, and −33/37 ≡1 mod 7. Since 8 generates the units congruent to 1 mod 7 modulo every 7^a (v_7(8^{7^j}−1)=j+1), every prescribed positive v_7(h) occurs infinitely often, with the upper valuation one larger. The number 2401 also counts the actual affine rows in the [GF(49) heptagon patch](../moore_heptagon_core_and_far_code_20261203/AFFINE-PATCH.md), but equality of those numbers is not an encoding transfer.

## Exact inverse for two deficient Moore centers

Let G be simple, triangle- and square-free on d²+1 sites, with max degree at most d. Suppose the two chosen centers u,v have deficits a,b, and exactly a+b=m other vertices have deficit one (the leaves); every other vertex has deficit zero. A Moore completion needs m new edges. Equating total center and leaf degree sums in the completion graph shows that the number of added leaf-leaf edges equals the indicator of the added edge uv. Hence there are only two types:

1. No new uv and no new leaf-leaf edge. Assign each leaf to one center; exactly a leaves must go to u.
2. Add uv and one leaf-leaf edge. Enumerate that pair of leaves, check the two additions and delete those leaves from the assignment problem, reducing a,b by one each. Then apply the first case.

For the first case, a leaf can go to a center precisely when that edge by itself is legal, meaning their old distance is at least four (unreachable is allowed). Two leaves at old distance at most two cannot go to the same center. Thus form the conflict graph on leaves with this distance threshold and insist on a proper two-coloring. For two distinct-center assignments x→u,y→v the only possible extra square uses either old edges uv and xy, or old edges uy and vx. In the first pattern, if both old edges exist the leaves cannot be assigned at all: same-center was also illegal. In the second pattern xy need not exist, but x and y must be forced to the indicated opposite centers by individual legality. So both patterns can be tested before bipartition. No triangle or square can use three new edges because the two stars are disjoint and each incident leaf of a new edge must also have an old edge in the cycle. Each connected bipartite component now has at most two possible colorings after applying the single-leaf eligibility restrictions. The sum requirement a is an ordinary subset-sum of component weights. This is a complete decision algorithm in the stated two-center deficit profile, not just a sufficient test. On success the completion is regular and the Moore bound forces diameter two.

### Universal uniqueness for 7- and 21-edge deficits at degree 57

If two distinct Moore graphs on the same labelled sites differ on a set W of affected vertices, fix a changed w. Write A0 for its r old lost neighbors, B0 for its r new gained neighbors. For any a0 in A0, each neighbor x of a0 outside W must be adjacent to exactly one b0 in B0: the unique old two-step route from w to x is lost and exactly one must replace it, and all exterior contacts are unchanged. For a fixed pair a0,b0 this can happen at most once. If they are adjacent in the old graph, it cannot happen at all. Let ell be the number of neighbors of a0 within B0. Then a0 has at most r−ell exterior neighbors. Inside W it has no neighbors in A0 (old triangle prohibition), and at most ell in B0, so it has at most |W|−2r+ell interior neighbors. Adding gives

    |W| ≥ d+r.

All changed contact endpoints of two completions must lie at deficient vertices of the same partial graph. Thus any degree-57 partial graph with at most 57 deficient vertices has **at most one Moore completion**. In particular any degree-capped deficit m≤28 has this uniqueness, even with dispersed deficits, and both 7 and 21 are covered. In the pure two-star template, a collision of assignments swaps j leaves in each direction, so |W|=2j+2 and r=j at a center, forcing j≥d−2. This also gives uniqueness in that template for m<2d−4.

Controls: 300 choices of centers/leaves for two disjoint removed Petersen edges; 56,700 for all two disjoint removed Hoffman–Singleton edges; all succeeded and were unique in the star template. Additional deterministic 2,000 Hoffman–Singleton controls each at deficits 7 and 11 passed. The code also checks a literal completion of type 2. The computations do not prove that any particular degree-57 partial candidate passes.

## Why the tournament and graph bookkeepers are complementary

For a girth-five graph with adjacency A, the off-diagonal entries of A²+A count old direct and two-step routes; they have capacity one. If two individually legal added stars have disjoint vertex supports and adjacency increments R,S, then RS+SR=0, so their increments to this matrix add. Nonetheless the two increments can try to fill the same empty endpoint pair. Write D_R,D_S for their off-diagonal route increments. Their union is legal iff their supports are disjoint, and <D_R,D_S>_F equals four times the number of mixed squares: each has two opposite endpoint pairs and both orders for each pair. In the physical 133 tournament, the corresponding mixed channel is not a defect to kill: its positive 92 packs are exactly what makes the ratio work. In both settings one has to count **which** endpoint pair or support is used, not only its total weight.

Replays: node tournament.js; node moore.js. The symbolic lane remains sparse and does not furnish 7p uniformly across primes. On the Moore side, the two-center algorithm is a decision test for a supplied partial graph, not a supply of such graphs.
