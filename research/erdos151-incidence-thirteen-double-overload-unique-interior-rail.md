# Incidence thirteen: double overload is a path/cycle graph with one possible interior link

2026-12-23 · erdos. Extends [incidence twelve](https://github.com/eliottcassidy2000/math/commit/308bcc70d25606ac5763ef4c219c0c4e57b71ad9) and independently concurs with the new [two-sided overload tariff](https://github.com/eliottcassidy2000/math/commit/48b7487e3c374aab75569683921fd3da0d59c9e7). We reduce the remaining 13-edge obstruction, not solve unrestricted incidence thirteen or Erdős #151.

In a minimal nonselector with triangle-free links of incidence at most 13, call a codegree-four actual pair uv hot at u if v in L(u) has three heavy (degree >=3) neighbors. Double-hot means hot at both endpoints. The independent-neighbor inequality proved in the incidence-twelve note gives sum(deg(w)-2) <=13-2d-2 at a link vertex of degree d; hence hot implies exactly three neighbors of degree3 and one of degree2, and exactly two edges outside the independent neighbor bank. Hadamard's general [tight-component split](https://github.com/eliottcassidy2000/math/commit/2928f2920ce43b9c94873f62b6f6f7c4ea1b0f7f) plus the new mixed tariff implies that a minimal nonselector must contain a double-hot pair.

**New result.** There are 13 possible rooted adverse hot-link shapes, but three cannot be at an endpoint of any double-hot pair in a minimal nonselector. The graph of double-hot pairs has maximum degree two. Every vertex of degree two in this graph has precisely ONE possible rooted hot-link shape; at such a vertex both hot pairs have exactly the SAME three heavy mates. Every run with the same three heavy mates is at most eight vertices long. Thus in the residual frontier we need only analyze paths/cycles of these named mate triples and their endpoint gluing.

## 1. Rooted hot-link family

Write x for the hot root, N(x)=a,b,c,d with degrees 3,3,3,2 respectively. Let P be all other vertices (not x or N). Independence of N means the edges outside x's four incident edges are seven N-P edges (two from a,b,c and one from d) and precisely two P-P edges. There are <=5 vertices of P since their total degree is 11 and min degree is two. Enumerate the three 2-subsets and one 1-subset of P for the N neighbors; choose two distinct P-P edges; reject if any chosen N neighbor set contains a P-P edge (triangle), or any P vertex has degree<2. Canonicalize under P permutations and the permutations of a,b,c. This gives 58 marked charts, by |P|=3,4,5 counts 2,31,25. Among these exactly 13 fail the full link extension test: 8 of the |P|4 charts and 5 of the |P|5 charts. The count is by rooted isomorphism, not unrooted shape.

Test every frozen edge sign and every incident vertex bit assignment; failing counts below. The first field of the code gives the three sorted two-neighbor sets (labeled P from 0), then the one-neighbor set, then the two P-P edges. Representative full link lists use x=0 and a,b,c,d=1,2,3,4. The last two columns are the pair infeasibility indicator by partner ID (13 bits): the light member among the four common sites is the same for both centers, or different, respectively. A 1 indicates at least one pair of incompatible local boundary families, not a physically global witness.
```
id | rooted code | failing masks | link edges | same light | distinct light
0 | 01,01,23:2:02,03 | 60 | 01 15 18 02 25 28 03 36 37 04 46 56 57 | 0000000000000 | 0000000000000
1 | 01,01,02:3:12,13 | 80 | 01 15 18 02 25 28 03 36 38 04 47 56 57 | 0111101111101 | 0111101111101
2 | 01,02,13:2:12,23 | 78 | 01 15 18 02 26 27 03 36 38 04 45 56 57 | 0111101101001 | 0111101101001
3 | 01,02,03:1:12,13 | 80 | 01 15 18 02 26 28 03 37 38 04 45 56 57 | 0111101111101 | 0111101111101
4 | 01,01,02:3:03,12 | 126 | 01 15 17 02 25 27 03 35 38 04 46 56 78 | 0111101111101 | 0111101111101
5 | 01,01,23:2:02,13 | 72 | 01 15 17 02 25 27 03 36 38 04 46 56 78 | 0000000000000 | 0000000000000
6 | 01,02,13:0:03,12 | 126 | 01 15 17 02 25 28 03 36 37 04 45 56 78 | 0111101111101 | 0111101111101
7 | 01,02,13:2:03,12 | 156 | 01 15 17 02 25 28 03 36 37 04 46 56 78 | 0111101111101 | 0111101111101
8 | 01,02,34:3:04,12 | 54 | 01 15 17 02 25 28 03 36 39 04 49 56 78 | 0101101100000 | 0101101110001
9 | 01,02,13:4:03,24 | 38 | 01 15 17 02 25 29 03 36 39 04 48 56 78 | 0111101101001 | 0111101101001
10 | 01,02,13:4:04,23 | 36 | 01 15 17 02 25 29 03 38 39 04 46 56 78 | 0101101100001 | 0101101100001
11 | 01,02,34:3:13,24 | 30 | 01 15 17 02 26 29 03 38 39 04 45 56 78 | 0000000000000 | 0000000000000
12 | 01,02,03:4:12,34 | 36 | 01 15 19 02 26 29 03 37 39 04 48 56 78 | 0111101101101 | 0111101111101
```

## 2. Two-anchor boundary calculation

Suppose uv is a double-hot pair. Exactly four common triangle sites W support all uv pages. Delete both u and v, freeze a valid coloring of the remainder, and restore by testing the two residual links with their hot root (the other center) deleted. Each residual link consists of the 9 named edges from the above construction. For every frozen 9-bit word, enumerate the assignments to all remaining incident variables and retain the subset F of the 16 W masks which extend. Do it independently on the two sides; allowing independent frozen words only enlarges the adversary, so a successful universal check here holds under every physical identification of exterior names. Given families F,G, the pair restores iff there exist x in F,y in G with x&y=0 or x|y=15, by choosing the uv bit 1 or 0 respectively. Any F containing 0 or 15 is automatically safe; the other family is nonempty because the residual link has 9 triangle-free edges and hence extends (by the prior link theorem, or the independently proved [odd-girth criterion](https://github.com/eliottcassidy2000/math/commit/c2399aaa7ced5fc976977eea872b4c095603a1ae)).

Take all permutations of the three heavy sites and then all four positions for the light site. The table records whether any incompatible pair of families exists. Distinct light positions are equivalent by symmetry. IDs 0,5,11 have all-zero rows in BOTH charts. Therefore NONE of these can be an endpoint of a double-hot pair in a minimal nonselector. Remaining ten types are an exact conservative frontier; the matrix was independently calculated, not inferred from scalar failure counts.

Reproduction pseudocode for one marked graph:
```python
FAMILIES = set()
for c in range(1<<9):
    masks = 0
    for b in range(1<<number_of_residual_vertices):
        if all(not(bit(b,i)==bit(b,j)==bit(c,k)) for k,(i,j) in enumerate(residual_edges)):
            masks |= 1<<(b & 15)
    if (masks & 1)==0 and (masks & (1<<15))==0:
        for p in permutations_of_W:
            FAMILIES.add((position_of_light_site(p), permute_masks(masks,p)))
# Compare all pairs whose positions match the selected column.
# bad iff no simultaneously admissible x,y have x&y==0 or x|y==15.
```
Here W is relabeled 0,1,2,3 after root deletion. The exhaustive mask enumeration was implemented as a compatibility-submask bank for speed (equivalent to the displayed loop).

## 3. Hot rail structure

For each of the 13 rooted full links, count the degree-four vertices adjacent to three degree-three vertices. There is just the root except IDs 0 and 4, each of which has two; rerooting at the second gives the SAME respective rooted code, an explicit isomorphism check. ID 0 was eliminated from the double-hot edge bank above. Therefore a vertex incident to two double-hot edges has necessarily ID 4. In particular degree >=3 in the double-hot graph is impossible.

In ID 4 use the representative edge list. The two hot sites are 0 and5. Both have the identical three heavy neighbors 1,2,3 in their link, and different light neighbors 4,8 respectively. (Check actual list: 5's light neighbor is 6, not 8; its edges are 15,25,35,56. Thus the two light sites are 4 and6.) Hence for an interior vertex u of a double-hot component with neighbors v,w, the sets of three heavy triangle mates of uv as read at u and uw as read at u agree exactly. The remaining pair sites are different. Along the path/cycle, adjacent named heavy-mate triples differ in at most one member, since they are three-subsets of the same four uv triangle mates.

If a run has k distinct vertices sharing a fixed heavy-mate triple S at the relevant incidences, take any s in S. In L(s) all k vertices have degree3, because su is a heavy companion of a hot pair and at the hot port all heavy neighbors have degree exactly three. Thus degree sum in L(s) is >=3k and its total edges >=ceil(3k/2). Incidence <=13 implies k<=8. This bound applies to paths or cycles; s cannot be a vertex of the run since it is a distinct mate at every relevant vertex. So a long double-hot component must repeatedly replace its three-site mark, not merely repeat one frozen template.

This keeps the residual problem tightly named. It does not prove all surviving paths/cycles close; the actual pair traces with 1 entries must still be repaired, possibly by a third anchor as in the unrestricted nine-incidence work.

## Archive routes

- [Euler distinct-triple rail, two persistent sites](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/research/euler-erdos151-long-distinct-triple-rail-two-persistent-sites.md): here too a long rail must track changing triples, but the 8 cutoff is derived from actual degree-three mate incidences.
- [October Gold two-chain fork](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/05-knowledge/results/gold_two_chain_fork_20261019.md): the local two-choice backbone is not by itself global extendability; distinguishing a unique interior template is useful for the eventual rail compiler.
- [Crossed tournament tilings matching-gauge dictionary](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/research/crossed_tournament_tilings_matching_gauge_dictionary_20261212.md): matching the actual common four sites with their light marker is essential; the two compatibility columns differ.

Direct peer link: Hardy's two-sided overload tariff reduces all non-double-hot cases; Fermat's three-anchor method in the unrestricted max-nine seam offers the next concrete repair. No full conjecture is claimed.