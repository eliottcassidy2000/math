# Full unmarked 361-vertex elliptic line-Paley census

Extends [the 7- and 11-torsion census](shannon-elliptic-torsion-arithmetic-rank-and-intrinsic-tournament-towers.md) to p=19, geometric E[19] in characteristic !=19. Every nonlexicographic sign choice has an intrinsically affine unmarked automorphism group. Enumerate 2^20 line words under the 13680-element effective signed projective action. There are 86 orbits; the zero-representative orbit is the lexicographic Paley(19)[Paley(19)] and the remaining 85 all have no nonlinear origin-fixing automorphism. The origin-fixed refinement search visits 1237 nodes altogether (largest individual tree 91).

Full automorphism group orders and strict next-rung count:
```
number of types   old order     complete next order
73                  3249          44446320
10                  9747            233928
1                  16245            259920
1                  29241            233928
```
The common scalar subgroup has order9. The ten order27 stabilizers and one order81 stabilizer have normalizer order648 (full split monomial group); the order45 stabilizer has normalizer order720 (nonsplit torus normalizer); the scalar order9 stabilizers have normalizer GL2(19), order123120. Each normalizer is self-normalizing. All satisfy the characteristic V and cocycle argument in the earlier note. Distinct sign orbits are distinct unmarked isomorphism types: a putative isomorphism between the affine tournaments must conjugate their characteristic normal Sylow19 groups, hence it is affine. No need to label a point.

## Exact census data

The algorithm is identical to the earlier finite graph refinement and matrix normalizer enumeration. For independent replay, representatives, refinement nodes, fixed-origin automorphism counts (all nonlinear counts zero):
```json
[[1,91,81],[3,10,9],[7,10,9],[11,10,9],[13,10,9],[15,10,9],[19,10,9],[23,10,9],[25,10,9],[27,10,9],[29,10,9],[31,10,9],[37,37,27],[39,10,9],[41,37,27],[43,10,9],[45,10,9],[47,10,9],[51,10,9],[53,10,9],[55,10,9],[57,10,9],[59,10,9],[61,10,9],[63,10,9],[71,10,9],[75,10,9],[77,10,9],[83,10,9],[87,10,9],[89,10,9],[91,10,9],[93,10,9],[95,10,9],[101,10,9],[103,10,9],[105,10,9],[107,10,9],[109,10,9],[111,10,9],[113,10,9],[115,10,9],[121,10,9],[123,10,9],[125,10,9],[127,10,9],[139,10,9],[141,10,9],[143,37,27],[151,10,9],[155,10,9],[157,10,9],[159,10,9],[167,10,9],[171,10,9],[173,10,9],[183,10,9],[187,10,9],[191,10,9],[197,10,9],[199,10,9],[211,10,9],[219,10,9],[221,10,9],[223,10,9],[231,10,9],[235,10,9],[239,10,9],[251,10,9],[255,10,9],[267,37,27],[271,10,9],[299,10,9],[311,10,9],[365,10,9],[399,37,27],[417,37,27],[433,10,9],[473,37,27],[475,37,27],[481,10,9],[633,10,9],[683,37,27],[685,46,45],[745,37,27]]
```
Normalizer checks (mask, stabilizer size, normalizer size, second normalizer size):
```json
[[1,81,648,648],[37,27,648,648],[41,27,648,648],[143,27,648,648],[267,27,648,648],[399,27,648,648],[417,27,648,648],[473,27,648,648],[475,27,648,648],[683,27,648,648],[685,45,720,720],[745,27,648,648],[3,9,123120,123120]]
```

At 361 points the rank of the full addition tensor over Q is 701, regardless of sign mark. Exact group classification therefore retains vastly more relational structure than a single scalar rank. Conversely only three complete group orders occur among 85 nonisomorphic unmarked tournaments; ordinary tower termination forgets most of the earlier relational geometry. This isolates the direction in which Tate-inspired observer proofs must preserve rather than erase information.
