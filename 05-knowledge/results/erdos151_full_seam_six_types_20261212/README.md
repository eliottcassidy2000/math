# Every frozen full seam has an exact six-type scheduling rule

December 12, 2026. Extends [Hadamard's one-double-type formula](https://github.com/eliottcassidy2000/math/blob/d346a234bc83bc7de173dd629836b99f43d935e6/05-knowledge/results/hadamard_erdos151_full_seam_one_double_type_exact_20261212.md) and [two-single-type theorem](https://github.com/eliottcassidy2000/math/commit/b7ff4fcc4520e1fb3c1ac5f28459bbeca0dee2af). For arbitrary populations of **all six** legal frozen diagonal words in K_(m,m,m), the minimum total number of red edges is an explicit polynomial-time dynamic program. For the full balanced case, **k copies of each of the six words**, the exact answer simplifies to
```
                            38 k² + 3 k .
```
This concerns the full seam optimization, not unrestricted Erdős #151.

## 1. A legal palette is a directed-triangle-free multipartite tournament

Orient a red edge in cyclic part order A→B→C→A and a blue edge opposite. The two possible directed triangles are exactly the two monochromatic triangles, so the color constraints are equivalent to no directed triangle. A frozen legal diagonal is a transitively oriented three-vertex chain, with one of the six orders ABC, ACB, BAC, BCA, CAB, CBA. Those six orders correspond to red masks 5,1,4,6,3,2 when the bits are AB,AC,BC.

A strongly connected component of this orientation meets at most two parts. Otherwise its induced orientation is a strongly connected three-partite tournament and must contain a directed triangle by [Guo and Volkmann, Cycles in Multipartite Tournaments](https://doi.org/10.1006/JCTB.1994.1075) (the length-three case of their partite-set cycle theorem). Order the strong components topologically. Inside any block, keep the frozen edges but make every other edge blue. This can never increase the red count and creates no directed triangle: each block meets at most two parts, and between blocks edges always point forward. Conversely, any ordered partition into at-most-two-part blocks that respects the direction of each frozen edge between blocks gives a legal palette by this prescription.

## 2. Singleton moves and bundles are sufficient

Consider a block meeting parts U and V, with U→V the cyclic red orientation. The only red edges kept inside the block are frozen pairs from the same layer. All these pairs join consecutive vertices in their frozen chain: otherwise that layer's intermediate third-part vertex would have to lie in the same block. Keep all such red pairs in one central bundle. Move all unpaired V vertices before it and all unpaired U vertices after it, as singletons. Every other cross-part edge within the old block stays blue; a frozen blue pair in the old block also keeps its required V-before-U order. Edges outside the old block are unchanged. Therefore every optimum has a schedule built from:
 
* a **singleton**: advance one layer's next vertex by one;
* a **bundle**: advance q layers whose next two vertices are a cyclic red pair U,V, placing all the pairs in a single tied block.

Ties are real: all off-diagonal contacts within a bundle are blue, while its q required marked edges remain red. Pairs from different orders can share the bundle only when their next two parts agree. For each red pair U,V there are just two eligible chain types, UVW at cursor 0 and WUV at cursor 1.

## 3. The recurrence for all populations

The state stores how many layers of each type have placed 0,1,2,3 vertices, with the last count determined by the population. This determines the cumulative part counts P_A,P_B,P_C. For a singleton in part U the incremental cost is P_pred(U) where pred(U) is the previous cyclic part. For a q-pair U,V bundle the cost is
```
                      q (P_pred(U)+P_U+1).
```
The first two terms count all red edges from earlier blocks to its two parts and the last counts its q fixed red edges. Terminal state has zero remaining cost. Minimizing over all valid transitions gives the exact optimum by the normal form above. There are O((m+1)^18) count states and O((m+1)^2) transitions per state. This is polynomial at fixed six types, though a dense implementation is intended for modest populations. It can return a witness by backtracking and is not merely an integer formulation whose optimality remains to be shown.

The [standalone recurrence](verify.cpp) recovers Hadamard's one-double formula on 221 population quadruples and gives 41 and 158 in the first two fully balanced cases.

## 4. Balanced closed form

For the lower bound, sample one layer uniformly from each of the six types. Its six-layer restriction needs at least 41 reds by the exact recurrence, of which nine are frozen. Therefore the full cross-type red count is at least 32k². Within each of the six equal-type classes every two-layer restriction needs at least two off-diagonal reds. This last check is on 64 bit strings for each diagonal type (see attached verification); for distinct doubled types it would be false and is not used. Adding the 9k frozen edge reds and the same-type off-diagonal count gives
```
                   32k² + 9k + 6k(k−1) = 38k²+3k.
```

Here is a uniform attaining schedule. A notation like `ABC:A` places the A vertex of every layer of type ABC. A brace is one tied bundle, with only frozen reds inside it. Each individual outside block below consists of a single part and may be emitted as (k) singleton moves.

```
 ABC:A, ACB:A, ACB:C, CAB:C, CBA:C,
 { ABC:BC, BCA:BC },
 ACB:B, BAC:B, CBA:B,
 { CAB:AB },
 BAC:A, BCA:A, CBA:A, BAC:C.
```
Each type's chain appears in the right order. The two bundles place 2k and k frozen red pairs, respectively. The recurrence gives consecutive nonzero costs 4k²+2k, 6k² (three B groups), 7k²+k, 15k² (three A groups), and 6k². This attains the lower bound for every k, not just those in the replay.

Three archive cues: [metagraph component condensation](https://github.com/eliottcassidy2000/math/blob/3b67a297616e9af91789ded26239ed5b50be92f3/05-knowledge/results/metagraph_component_condensation_20261129/README.md) suggested looking for ordered strong blocks; [the persistent order/height bundles](https://github.com/eliottcassidy2000/math/blob/5a3eaf2e3f946979a0b393c0f67708634e44ec17/05-knowledge/results/metagraph_order22_height23_19_81_20261202/README.md) suggested distinguishing individual labels from a simultaneous move; [the torsion clock strata](https://github.com/eliottcassidy2000/math/blob/0192c99445d8055a88e50de84069f2dea2f5369b/05-knowledge/results/kaczynski_torsion_exact_binary_clock_prime_density_layers_20261211.md) suggested keeping the fixed six-type population coordinates across scales. The theorem is a directed-matrix encoding of a frozen graph seam. It supplies neither an absolute shtuka nor a general triangle-transversal result.
