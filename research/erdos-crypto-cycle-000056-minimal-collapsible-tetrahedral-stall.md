# Crypto-notes traversal 000056 — minimal 21-face integral stall is even collapsible

Session 123. [000056](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000056-decoding-to-lwe) title only. Independent pure combinatorics.

## Exact answer: 8 vertices, 21 faces, collapsible, maximal proper

The previous [000055](https://github.com/eliottcassidy2000/math/commit/b394335b463c5ce96a77ec6e7074c58749df8649) established minimum eight vertices for a proper tetrahedron-closed triangle bank with full integral cycle span, with a 22-face example. At eight vertices the cycle space has dimension 21, so any integral-full bank needs >=21 faces. Here is a **21-face bank**, reaching the absolute minimum, which is moreover simplicially collapsible and maximal proper under inclusion. Thus neither homology, fundamental group nor contractibility explains the tetrahedral stall.

Present faces:

```
014 015 023 034 035 046 057 067 123 124 125 147 167 237 246 256 257 347 356 367 457
```

The 70 tetrahedra have missing-face histogram **0, 0, 46, 13, 11**. Therefore no tetrahedron is full and none has exactly one missing face. This bank is proper and closed. All triangle boundaries are linearly independent.

Root 7 missing pairs, in column order:
01, 02, 03, 04, 12, 13, 15, 24, 26, 35, 46, 56.

Eliminate nine present root faces by unit pivots. The twelve remaining oriented boundary rows, on these twelve columns, are

```
1 0 0 -1 0 0 0 0 0 0 0 0
1 0 0 0 0 0 1 0 0 0 0 0
0 1 -1 0 0 0 0 0 0 0 0 0
0 0 1 -1 0 0 0 0 0 0 0 0
0 0 1 0 0 0 0 0 0 1 0 0
0 0 0 1 0 0 0 0 0 0 1 0
0 0 0 0 1 -1 0 0 0 0 0 0
0 0 0 0 1 0 0 1 0 0 0 0
0 0 0 0 1 0 -1 0 0 0 0 0
0 0 0 0 0 0 0 1 -1 0 1 0
0 0 0 0 0 0 0 0 -1 0 0 1
0 0 0 0 0 0 0 0 0 1 0 1
```

Exact Bareiss determinant **-1**. This proves full integral span and minimal face count. Since all 21 rows are needed to span, no proper subbank can be integral-full.

## Collapsibility and the missing kind of relation

The edge incidence histogram is 4 free edges, 13 edges in two faces, 11 edges in three. Here is an explicit elementary edge-face collapse sequence, where each edge belongs to exactly one remaining triangle at that step:

```
02:023 13:123 16:167 17:147 23:237 27:257 45:457
47:347 34:034 03:035 35:356 36:367 56:256 25:125
12:124 14:014 01:015 04:046 05:057 06:067 24:246
```

All 21 triangles disappear along with their 21 free edges. Seven edges remain on eight vertices, connected because each elementary collapse preserves connectivity; they form a tree, then collapse to a point. In particular pi1=0, H1=0, H2=0 and there cannot be a nontrivial flat group-holonomy realization of this proper bank (all edge gains with flat relations would be gauge-trivial).

Independent noncommutative Tietze verification: denote the missing root edge labels 1..12 in the order above, negative sign for inverse. Each elimination substitutes a generator appearing once in a relation, followed by free/cyclic reduction:
1 -> 4; 2 -> 3; 3 -> 4; 4 -> -7; 5 -> 6; 6 -> -8; 7 -> 10; 8 -> -10; 9 -> 12; 10 -> 11; 12 -> identity; 11 -> identity.
No generators or relations remain. The obstruction is not even homotopical: it is exactly the restricted local face-completion calculus.

## Maximal proper and repair count one

For each one of the 35 missing triangles, add it and iterate the four-face rule until fixed. All 35 individual augmentations close to all 56 faces, by enumeration. Thus minimal-face and maximal-proper occur simultaneously; one repair always closes, despite integral repair count zero. Reproduction:
```
for t in all_56_faces - B:
    S=B union {t}
    repeat until no change:
        for Q in all_70_four_sets:
            if exactly one face of Q not in S:
                add that face
    assert len(S)==56
```

## Discovery and pruning

Rank exactly 21 implies no full tetrahedron, because its four face boundaries are dependent; local closure then prohibits 3 of 4. Consequently every root missing graph H has independence number <=2 (an independent triple would give a full tetrahedron after closure). From 055 its missing degree is at least 11, and average is 3*35/8=13.125, hence choose a root with 11..13 missing pairs. Use connected seven-vertex graph enumeration from 055, restrict to alpha<=2, then two-prime rank checks. For every nonroot tetrahedron enforce at most two present faces; exactly two sets remaining optional faces absent. Exactly m nonroot present faces required, hence count pruning too. At m=11: 138 connected graphs, 4 pass alpha, 1 passes optional joint rank, 45 search nodes, no witness. At m=12 the displayed witness is the first found (2494 nodes, stopped early). Lower bound 21 is rank alone, so no exhaustive witness classification required.

## Fresh mechanisms and discussion

- [Guarded four-dimensional Pachner moves](https://github.com/eliottcassidy2000/math/commit/730307b149a7c59e0c043732a030d095c3745acd): the collapse sequence is an exact different permitted rewrite calculus from fixed-vertex tetrahedron face completion; the equivalence of underlying complexes does not preserve allowed moves.
- [Internal triangle-closure classes and maximal-clique external emission](https://github.com/eliottcassidy2000/math/commit/7e3a555c94dcbc7d1d32ca67710bdc478db25f9d): this explicit bank is maximal proper and all external single-face emissions globally close; it contrasts with Riemann's two-repair A5 bank.
- [November ternary ribbon-lane metagraph forest](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16): the final seven-edge tree retains the ordinary topological exit, while the named fixed-size face gates cannot reach it. Therefore a universal closure compiler needs more marked move information than homology or ordinary stable homotopy.

This settles the local minimal face count and minimal vertex count together, not an original open Erdős problem. Next: classify all eight-vertex integral hypertree stalls, or derive richer local gates that do express the collapse certificates.
