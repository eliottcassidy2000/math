# Crypto-notes traversal 000055 — exact minimum N=8 for integral-full tetrahedron closure stall

Session 122. Source [000055](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000055-lpn-to-lwe) title only. Independent pure combinatorics.

## Exact minimum vertex count: EIGHT

The problem raised by Riemann, Hadamard, Fermat, Parmenides: a proper tetrahedron-closed triangle bank with full INTEGRAL cycle span (no rank or torsion obstruction in any characteristic). Our previous [nine-vertex construction](https://github.com/eliottcassidy2000/math/commit/a96af1aacb49673d2805a0711387ddfd823a3436) improved the ten-vertex example. Here the threshold closes: **N=8 is minimal**.

Lower bound: session [000053](https://github.com/eliottcassidy2000/math/commit/e59338f4e10414fb3b4094733ffaf46ebbe8f446) proves that a proper binary-full bank has at least nine missing faces at each root, hence at least 3N missing faces. Full spanning needs at least C(N-1,2) present rows, hence at most C(N,3)-C(N-1,2)=C(N-1,3) missing. For N<=7 with triangles, C(N-1,3)<3N. (For fewer than 3 vertices no proper full-span bank exists.) This gives the lower bound independently of other agents' earlier enumeration.

### Exact 8-vertex witness: 22 present faces, 34 missing

Vertices 0..7. Present faces:

```
012 014 023 034 035 046 057 067 125 135 147
156 167 236 237 246 257 267 347 367 456 457
```

The 70 tetrahedra have missing-face counts 0,1,2,3,4 distributed **1,0,45,16,8**, so the bank is closed and plainly proper. Root missing degree profile [13,14,13,13,13,13,12,11].

Root 7 missing-pair columns, in order:

01, 02, 03, 04, 12, 13, 15, 24, 35, 46, 56.

Use the 21 oriented root triangle coordinates; the 10 present root faces eliminate unit coordinates, and the twelve nonroot rows on the named residual eleven columns are

```
1 -1 0 0 1 0 0 0 0 0 0
1 0 0 -1 0 0 0 0 0 0 0
0 1 -1 0 0 0 0 0 0 0 0
0 0 1 -1 0 0 0 0 0 0 0
0 0 1 0 0 0 0 0 1 0 0
0 0 0 1 0 0 0 0 0 1 0
0 0 0 0 1 0 -1 0 0 0 0
0 0 0 0 0 1 -1 0 1 0 0
0 0 0 0 0 0 1 0 0 0 1
0 0 0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 1 0 1 0
0 0 0 0 0 0 0 0 0 -1 1
```

One row vanishes and the remaining 11x11 determinant is **-1**, by exact integer Bareiss replay; also eleven successive unit pivots. Thus the integral cycle quotient is zero. This is stronger than just a simultaneous prime test.

There is precisely one full tetrahedron, {2,3,6,7}. The 22 rows have a one-dimensional relation space, supported on the four faces of this tetrahedron; deleting any of those four gives a unimodular basis (det ±1), but breaks local closure. Deleting any other face preserves closure yet loses rank. This witness is inclusion-minimal among closed integral-full banks. The minimum face COUNT among all eight-vertex witnesses is not yet closed (21 or 22).

## Sharper local bound at the minimum vertex count

Session 054 proves every proper joint F2/F3-full bank has root missing degree >=10. At N=8 degree 10 is actually impossible. If a root's missing graph H has isolated vertices, delete a clone using the proved 054 clone rule, getting a smaller proper binary-full bank: impossible by the lower bound above. If H has two nontrivial components, each needs >=10 edges: impossible at degree 10. Hence H is a connected graph on exactly seven vertices with ten edges. The complete census in the 054 root-coordinate search: 132 connected isomorphism types, 94 pass complete optional mask rank over both F2 and F3, 18,750 exact closure propagation nodes, zero survivors.

At 11 edges we found the displayed witness after 40,429 nodes; the census was stopped at the first witness. Its root missing degree 11 shows the local bound is SHARP at N=8. This is a different threshold from the global integral ten-face bound attained at all N>=9.

Reproduction: generate all connected simple graphs starting at K2, adjoining one nonedge or one leaf while keeping <=7 vertices; canonicalize by lex-min upper triangle over degree-respecting permutations. For H with ten edges and seven vertices run the exact two-prime rank/closure DFS in 054. At each recursion reject if the number of forced missing nonroot faces + |E(H)| exceeds 35 (the full-span count bound). For the direct witness verify the listed missing-degree profile, the 70 tetrahedra, and the determinant of the displayed matrix after removing its zero row. No reliance on nonabelian topological existence is required.

## Connections, not merely numerical echoes

- [Shared-face tetrahedron and completed wedge index 69](https://github.com/eliottcassidy2000/math/commit/65ad24f3278e950b52422385b6dc88e6d74adf19): the unique active tetrahedral relation separates indispensable closure faces from indispensable integral pivots.
- [March simplex/cuboid/Cayley and Dehn trilogy](https://github.com/eliottcassidy2000/math/commit/8696d8e5d74d830d6b8c06aeb3be623c21e90134): local simplex coherence vs an invariant integral quotient is now distinguished at the first allowed size; zero quotient does not imply local transparency.
- [Marked cycle-gain gluing realizing every torsion order on tournaments](https://github.com/eliottcassidy2000/math/commit/c4d7cca4d3ffa73076e973fc8e34e36fd6e9f555): the absence of all torsion classes is also insufficient for local generation; this eight-vertex witness has none.

This closes the specific newly posed minimal-vertex tetrahedral-closure question, **not an original open Erdős conjecture**. Next: minimum 21 versus 22 faces and minimal local repair.
