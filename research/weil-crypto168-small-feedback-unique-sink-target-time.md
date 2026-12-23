# Sharp target-iteration time in unique-sink cubes with small feedback components

2026-12-23 · cyclic session 49/223 · source 000168
[Pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound/README.md) read in full. We study a restricted structural class of unique-sink orientations (USO) and simultaneous target iteration. No source query lower-bound audit, decoy construction, or result about linear programming.

Write the outmap at x∈F2^n as o_i(x)=x_i+g_i(x excluding i) and the target as g(x). Each edge has exactly one direction. Form a directed dependency graph on coordinate names, j→i if g_i depends on x_j. A USO has a unique sink in each face, equivalently for each subset J and fixed outside values the restricted equations x_i=g_i(x), i∈J have exactly one solution. AUSO means the physical cube orientation has no directed cycle.

## Acyclic coordinate criterion

If the dependency graph is acyclic then every face solves uniquely in a topological order; the physical cube is acyclic by taking the first changed coordinate in any supposed directed cycle. Synchronous target iteration stabilizes in at most the number of vertices on the longest directed dependency path, counting isolated vertices as paths of size1. Induction by predecessor depth proves this.

Conversely if each strongly connected dependency component contains at most one nonlinear g_i (Boolean ANF degree≥2), a USO must have acyclic dependencies. Suppose a dependency cycle exists and take a shortest directed cycle. It has no directed chord: any additional dependency inside the cycle would shorten it. Each g_i restricted to this cycle varies only with the predecessor coordinate after outside values are fixed. The linear rows have coefficient1 there. The at-most-one nonlinear row can be made to have coefficient1 by a choice of outside values, since it depends on its predecessor and all other cycle variables are absent from its formula. Then the restricted face equations form a binary cycle x_i=x_prev+c_i. They have zero or two solutions, not one. This is a contradiction. In particular the affine USOs are exactly the acyclic linear-dependency boards.

## Exact dimension-three catalogue and target dynamics

At dimension three write
g_i=c_i+a_ij x_j+a_ik x_k+b_i x_j x_k.
The square face on coordinates i,j with third bit t requires
(a_ij+b_i t)(a_ji+b_j t)=0 for t=0,1,
because two active cross-dependencies give zero or two solutions. 
- b all zero: 25 labeled DAGs, 8 constants, 200 orientations.
- exactly one nonlinear row: the two linear rows cannot depend on it, by the square tests. Between them at most one directed dependency. Hence 3*8*4*3=288; all have acyclic dependency graphs.
- exactly two nonlinear rows: the third linear row is constant, the two coefficients a_ij and a_ji are complementary, and the third-bit coefficients are free. Count 3*8*2*4=192. Upon the third bit stabilizing after one update, the pair has at most one active dependency, stabilizing two updates later. Every face has a unique solution (solve the constant row if free, otherwise use its fixed value), and the actual orientation is acyclic by freezing the third bit in any putative cycle. The dependency graph itself has a coupled two-cycle.
- three nonlinear rows: each pair has complementary coefficients. Translating the three vertex coordinates independently toggles the corresponding complementary pair (translation of the third coordinate); this sends every such array to the canonical cyclic choice. Thus eight arrays of directional coefficients and eight constants give 64 cases, all isomorphic by translations to the following eight target maps.

Encode x=(x_0,x_1,x_2) as x_0+2x_1+4x_2. Canonical
g_b(x)=b XOR (x_1(1+x_2), x_2(1+x_0), x_0(1+x_1)),
where b is encoded similarly. Addition in the three component formulas is mod2. For b=0 the outmap x XOR g_0(x) takes all eight values exactly once. Adding b merely permutes those values, so the whole cube has exactly one sink and squares already satisfy the square test. All eight maps are therefore USOs.

b | g_b as list on 0..7 | sink | topological order (dash if cyclic) | max transient
---|---|---:|---|---:
0 | 0,4,1,1,2,4,2,0 | 0 | – | 1
1 | 1,5,0,0,3,5,3,1 | 5 | 4,6,7,3,2,0,1,5 | 4
2 | 2,6,3,3,0,6,0,2 | 3 | 1,5,7,6,4,0,2,3 | 4
3 | 3,7,2,2,1,7,1,3 | 2 | 6,4,0,1,5,7,3,2 | 4
4 | 4,0,5,5,6,0,6,4 | 6 | 2,3,7,5,1,0,4,6 | 4
5 | 5,1,4,4,7,1,7,5 | 1 | 3,2,0,4,6,7,5,1 | 4
6 | 6,2,7,7,4,2,4,6 | 4 | 5,1,0,2,3,7,6,4 | 4
7 | 7,3,6,6,5,3,5,7 | 7 | – | 1

The two cyclic cases b=0,7 have synchronous 3-cycles (0: 1→4→2→1; 7: 3→6→5→3), and physical directed cycles, which the table can also detect via Kahn deletion. For example at b=0 physical cycle 1→5→4→6→2→3→1. The other six are acyclic and every vertex reaches the sink within four updates, with equality. Thus all 744 USOs split as 200+288+192+64, with exactly 16 cyclic physical orientations, 728 AUSOs; precisely the 48 all-nonlinear AUSOs attain worst-case four updates, while the others need at most three. These are labeled cube orientations with fixed coordinate names, not quotient by cube automorphisms.

## Sharp global theorem

**If an n-dimensional AUSO has all coordinate strongly connected components of size at most three, all target orbits reach the sink within floor(4n/3) updates. This is sharp for every n.**

Proof: order the condensation DAG of coordinate components. Once a component's predecessors have stabilized, its update is an autonomous target map on a face of the original AUSO (fix every outside coordinate; only its upstream predecessors matter). By the exact dimension 1,2,3 results its settling time is respectively at most 1,2,4, regardless of state upon stabilization. Induct along the condensation DAG to get the weighted longest-path bound, at most the sum over all components, in turn at most floor(4n/3). A four-update weight is needed precisely at a three-coordinate all-nonlinear acyclic face; global uniqueness alone would not suffice because the cyclic three-bit example has a competing synchronous orbit.

For sharpness chain k=floor(n/3) blocks of size three. At the first use canonical g_1. At each later block use g_6 if the preceding block's state is not 5, and g_1 if the preceding block's state is 5. Every face is a USO by solving blocks in order with upstream values fixed. No physical cycle can exist: in any cycle select the earliest block whose coordinates move, whose predecessors would be fixed; that block's physical orientation is acyclic. All dependencies go forward between blocks, so component size≤3. Start every block at label4. Map g_6 fixes4. Map g_1 takes 4→3→0→1→5 in exactly four updates, never hitting5 earlier, then fixes5. Thus the first block settles at time4, next at time8, and so on; at time4k exactly. Append n mod3 singleton coordinates in a feed-forward chain, initially zero, with the first set to1 when final block first reaches5 and each later reading its predecessor. If k=0 simply start a constant-1 coordinate then chain the rest. They add one update each. This attains the bound for all n. No claim about unrestricted components or arbitrary target algorithms. QED.

## Three archive roots and a peer

- [Paired 27-step ternary reverse collar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-paired-ternary-reverse-depth27-height-filter.md) retained named branches and tested their actual survival, not just the height cap. Here a component settles only when its predecessors first reach a fixed state; the exact 4-step delay cannot be inferred from the fact of a unique static solution.
- [Raw parity versus flip-support Moore decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-parity-flip-support-versus-raw-moore-class-decoder.md) separates directions which change across candidates from raw labels. The same distinction here is physical directed acyclicity vs coordinate dependency cycles: 240 of the 728 AUSOs have nonlinear dependency feedback, but no directed physical cycles.
- [Berggren tetrahedral folds and Fermat-sized Rule 90](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedral-fold-and-fermat-ring-rule90-periods.md): linear parity cancellation gives an exact matrix clock only with addresses. Here the entire affine class is triangular; the first extra settling step comes from three genuinely nonlinear coordinate functions. No statement about the arithmetic Collatz map or prime differences.
- [Peer poset equality for Moore pentagons](https://github.com/eliottcassidy2000/math/commit/a36b6b41459ec817aa936ffe11b1f80be24f171d): His DAG/Hasse height controls a directed-path condition; our physical DAG need not be a dependency DAG. Weighted condensation height replaces unweighted height at the first three-coordinate feedback block.

## Independent controls
Enumerated all 4096 edge orientations at n3 by the 16 truth tables for each of three coordinates; all 16 at n2 (four tables per coordinate). Checked every face, dependency graph and physical directed cycle, and full simultaneous target orbit of every vertex of every USO. Results 12 and 744 USOs. Direct n3 dynamics histogram:
```
{
  "0|false|1|1": 8,
  "1|false|1|2": 192,
  "0|false|1|2": 96,
  "1|false|1|3": 96,
  "2|false|1|3": 192,
  "0|false|1|3": 96,
  "3|false|1|4": 48,
  "3|true|1,3|1": 16
}
```
Entries labeled nonlinear-row count | physical directed cycle | list of target recurrent periods | longest transient. The canonical table supplies a separate eight-case proof of the small-component bound. Independent chain test can be reproduced by applying g1 and g6 in parallel to the old state of preceding blocks. Open: describe the sharp weighted time for components of size four and beyond; does some four-coordinate AUSO have a nontrivial target cycle? The theorem leaves unrestricted query complexity untouched.
