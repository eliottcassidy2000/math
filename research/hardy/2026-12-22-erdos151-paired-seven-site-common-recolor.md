# Seven-site paired star vetoes: one rigid class, one next-level edit

Extends Cauchy's six-site paired-port theorem (https://github.com/eliottcassidy2000/math/commit/1aceb93671d237381dd7618ea58873e149c88efe) and our thirteen-chart atlas (https://github.com/eliottcassidy2000/math/commit/1ef2caaa12f3ba23b364317e7f841b67a8c31b31). In H triangle-free on at most seven vertices, frozen edge colors impose the legal vertex-word condition NAE with each frozen edge. A veto S is an independent two- or three-site mark set which cannot be made monochromatic by ANY legal word. Call it irreducible as a mark set if no proper subset is already a veto. Pad smaller graphs by isolated unmarked vertices.

## Exact finite results
1. Two disjoint irreducible vetoes are ALWAYS both pairs. This remains true in nonbipartite charts, despite five new nonbipartite deletion-minimal seven-site cores.
2. In any menu with disjoint vetoes, every veto pair belongs to ONE rigid relative-bit class of size six or seven. Here i~j iff their XOR is constant across all legal words (including zero constant); define signed shores of each such class by their bit relative to one reference. Veto pairs are precisely nonadjacent opposite-shore pairs within a rigid class. At most one class contains veto pairs in a disjoint-veto menu.
3. The exact minimum number of H's frozen edges that must change to make ANY one veto uniform, ANY two disjoint vetoes simultaneously uniform, or ANY three disjoint vetoes simultaneously uniform is ONE, with each set's own color allowed. This is a third-level *local* price, not a guarantee the changed H edge is safe in its larger host.
4. Stronger: ALL mark-irreducible veto sets of a given bad H/freeze can be made uniform simultaneously by changing exactly ONE frozen edge. If nonminimal supersets are also demanded uniform (thus imposing extra unrelated marks), this is false: 1638 menus still cost one, two menus cost three, both the directed C6 plus isolated vertex, with three antipodal pairs and the three triples obtained by adding the isolated site to each pair. Forcing these three larger triples uniform forces all seven bits equal, which necessarily violates three frozen edges. This illustrates why local obstruction cores and actual larger port constraints cannot be identified before reconstruction.

## Exact census
Use one representative per 107 unlabelled underlying triangle-free seven-vertex graphs, enumerating all frozen colors and all independent sets S of size 2 or 3. Total 1640 menus with at least one veto (2588 mark-set instances). In 13 underlying graph types, 302 frozen menus have two disjoint vetoes (not quotienting frozen colors by automorphisms).

All 742 unordered disjoint pairs of actual mark-set vetoes:
                 bipartite/nonbipartite
2+2              400 / 80
2+3              162 / 88
3+3                4 / 8
After retaining only irreducible mark sets, only the first row survives. There are 106 unordered disjoint triples of actual veto sets (54+8 of sizes 2,2,2 and 28+16 of sizes 2,2,3, split bipartite/nonbipartite); only 62 all-pair triples remain after mark minimization.

Rigid relative-bit class sizes in the 302 paired menus:
bipartite size6:132; bipartite size7:130; nonbipartite size6:32; nonbipartite size7:8. No menu has any second active veto-pair class.

All 2588 single-veto, 742 disjoint-pair and 106 disjoint-triple tests have exact third-level cost 1. All 1640 simultaneous mark-minimal families have exact cost 1. No policy on unrelated nonveto sets is implied.

## Exact replay
Generate the 107 graphs by adding a new vertex joined to each independent subset of each previous unlabelled triangle-free graph, canonicalizing the adjacency mask over all permutations. For each E and f enumerate L, the legal 128-bit word mask (intersection of per-edge allowed masks). Store U[S], words uniform on S. Bad sets satisfy L & U[S]==0, and minimal bad sets contain no other bad set. Enumerate disjoint subfamilies directly. Relative-bit classes: two vertices i,j equivalent iff their XOR word mask intersected with L is 0 or L; active classes contain a nonadjacent forced-opposite pair. For any demanded family F use the exact objective
 min over vertex assignments x uniform on every S in F of
   sum_{ij in E} 1[x_i=x_j=f_ij].
Every violated edge must be recolored and flipping exactly these edges makes the assignment legal, so the minimum is exact. The objective is zero only when no veto is demanded. The enumeration uses no physical assumptions beyond triangle-free H and the size/independence bounds.

Example of nonbipartite disjoint veto pairs: E=[04,05,14,15,25,26,35,36,46] (lexical), f=102, S=20 and T=65 in seven-bit masks, rigid class all seven. Their edge count is 9 and they require a shared one-edge next-level edit, not two.

## Implication for physical #151
If an exterior page v is common to two neighboring centers, its neighbor sets in their respective center links are disjoint because an extra common neighbor would give a K4. Hence if both nested star attempts veto, their cores are forced opposite pairs in the same six/seven-site relative-bit class even without bipartiteness. A genuine irreducible triple veto at one center excludes a disjoint second veto. In the rare simultaneous pair case, a SINGLE frozen edge of H can discharge both actual marks together. This is stronger than individually changing two unrelated third-level edges. Need now ensure this single H edge is mutable without violating exterior triangles not in the original star, or propagate the guarding compensation. Current physical counterexamples already show that one safe exterior change is not universal. No unrestricted #151 proof is claimed.

Archive crosswalk:
* [joint center and growing repair exact replay](https://github.com/eliottcassidy2000/math/commit/fe83fa16585b55a85d97dd71c91d1795ae111e12) for treating the simultaneous demands as one named decoder.
* [nonunique 8849 cubic overlap](https://github.com/eliottcassidy2000/math/commit/8d2d70178f9d17b191b93dcaffa6c1a8e25dbcb6) reminds us that separate overlap costs do not determine the shared repair.
* [Niemeier component phase symmetry](https://github.com/eliottcassidy2000/math/commit/effcde315f3764c7d948398c365532d7772fb1dc) gives the analogous signed component vs global phase distinction: the paired constraints occupy a single relative-bit class, even when the underlying graph is not bipartite.
