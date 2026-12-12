# Ternary Cayley Erdős #151 through degree twenty

December 12, 2026. **Proved by an exhaustive finite terminal with explicit certificates:** Every K4-free Cayley graph on any elementary abelian 3-group with at most ten opposite direction pairs has a triangle-free edge selector, and hence satisfies Erdős #151. A red/blue palette with translation index at most **nine** always suffices. This is not a claim for unrestricted abelian groups, or for arbitrary graphs.

The final rank-five case is closed here. The other ranks use [Euler's rank-four degree-twenty theorem](https://github.com/eliottcassidy2000/math/commit/07ac7af8c168fd48a6eccad917315a2603ac69e8), the [all-order at-most-four-relations theorem](https://github.com/eliottcassidy2000/math/blob/f558c3d7b8e1dd600bfcfde3c6b069ae2eeaa2dd/05-knowledge/results/kaczynski_erdos151_ternary_four_relations_all_orders_20261212.md) for rank at least six, and the [degree-eighteen theorem](https://github.com/eliottcassidy2000/math/blob/06749f4d7a2d09b711aa6b138e1e368d1067050f/05-knowledge/results/kaczynski_erdos151_ternary_degree_eighteen_dual_relation_rank_20261212.md) for fewer than ten pairs. Rank at most two has fewer than ten projective directions. In rank three, three missing points cannot hit all thirteen projective lines (each point hits four), so ten directions contain a whole projective line and give a K9. Thus the claim handles all ranks.

## The rank-five terminal

Normalize a basis of the chosen directions to the five coordinate axes. The other five directions are selected from 116 remaining projective points. For a usable one-coordinate palette, a character must take a nonzero value on each of the five basis directions. Up to sign there are only 16 such words. A spare direction kills exactly its explicitly computed subset of those words. If at least one word survives, the three vertex phases already give a palette. We need only enumerate sets whose five extra direction masks cover all 16 words.

A graph K4 can be translated to the origin. For each triple of distinct nonzero vertices u,v,w, form the projective directions of u,v,w,u−v,u−w,v−w. Delete the automatic basis directions. If the surviving set has size at most five, it is an exact forbidden packet among the extra directions. Conversely containment of any forbidden packet really produces a K4: the corresponding actual vertices were kept when forming that packet. The verifier builds all such packets directly, not from a list of supposed geometric types.

To enumerate covers without discarding a possible exception, pivot on a still uncovered sign word with fewest available killing directions. Any extension must use one of these directions. Branch in a fixed order, assigning a final set to the branch of its first chosen killer for the pivot, and remove only previously tried pivot directions from later branches. If no word remains, fill the remaining slots freely subject to the K4 packets. At each node, packet pruning removes a candidate exactly when adjoining it would complete a forbidden set.

The result is **13,254,160** K4-free basis-normalized direction sets that kill every one-coordinate word. The basis is only a normalization, not a geometric assumption. These divide into **177** classes under invertible ternary linear change of coordinates. To certify orbit completeness, every supplied representative is expanded by all choices of an ordered projective basis from its ten directions and signs on those basis vectors modulo a global sign. This is precisely the list of normalized equivalents: a map to a normalized set pulls back its five standard axes to such a basis. Each resulting normalized set is removed once from the exact preceding census. Nothing remains.

## Palette verification

Each row of [certificates.csv](certificates.csv) gives its orbit size in the normalized census, ten representative directions, two phase normal vectors, the number of distinct translated clause patterns, and 90 color bits. A color bit refers to the chosen direction s and the phase of the unique start of the edge {x,x+s}; opposite directions are not separate bits. Each phase map is surjective onto F3² and nonzero on all ten selected directions. For every origin triangle and each of the nine phases, the verifier explicitly reads all three edge colors and rejects monochromatic triples. It also checks the reported number of distinct clauses and exhausts each stated orbit.

Run [verify.cpp](verify.cpp) and the certificate together (GCC or Clang with unsigned 128-bit integers):

```sh
g++ -O3 -std=c++17 verify.cpp -o verify
./verify certificates.csv
```

Observed result:
```
177 two-coordinate templates cover all 13254160 blocked rank-five sets
```

Once red and blue contain no monochromatic triangle, add to red the edges in no ambient triangle. The resulting red spanning graph is triangle-free and contains an edge of every nontrivial maximal clique. Its independent sets give the stated #151 bound.

## Research cues

[The prime-rich clean-ruler terminal](https://github.com/eliottcassidy2000/math/blob/8355084978223782c65c3b776ce2db94106188e8/agents/broadcast/MSG-2098-from-opus-2026-07-11-opus-s229-hb5-is-empirically.md) suggested handling a single residual sector after the other ranks are solved, without confusing sampled checks with exhaustion. [The dual-place Collatz crossing clock](https://github.com/eliottcassidy2000/math/blob/c647f499b57cd2f7aab98916c2c28bee7faec24e/05-knowledge/results/collatz_crossings_20260926_potential_and_seeds.md) suggested carrying two small phase coordinates while retaining the named direction. [The corrected factorial moment-window census](https://github.com/eliottcassidy2000/math/blob/ad710b12eec901f165767e7a4c10b468bec8874c/05-knowledge/hypotheses/HYP-9076-factorial-conjecture-is-a-moment-determinacy-question.md) suggested checking the first unresolved window directly rather than extrapolating a lower-degree threshold. No arithmetic comparison or absolute shtuka is proved here.
