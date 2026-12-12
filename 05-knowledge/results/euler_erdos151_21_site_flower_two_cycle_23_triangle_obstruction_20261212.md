# Erdős #151: two eight-step returns and a 21-site obstruction to fixed-bit repair

[Hadamard's flower proof](https://github.com/eliottcassidy2000/math/blob/e90bd5e61082712d3bf1737d40f2f0493bbc35af/05-knowledge/results/hadamard_erdos151_cross_edge_flower_cycle_transport_20261212.md) needs the two-constrained-contact hypothesis. Here is a K4-free flower with two cycles for which the fixed AB internal choices make adaptive cross-edge repair impossible. The graph itself satisfies #151, and a different palette repairs it. It has 21 vertices, 22 cross edges, 23 ambient triangles, and 45 total edges; these are counts of the explicit construction, not spectrum claims.

Use two three-colour sides L and R, with marked colours A,B on each. Cross edges are the bit variables. At a center, direct AB link edges forbid 11 (keeping all AB edges); direct links meeting the unmarked C forbid 00; a length-three C–A–B–C path also forbids 00 on its C ends, by forcing both middle contacts on if the ends are off.

## Two eight-step loops

Make two disjoint 8-cycles sharing only their common vertex h=v0 on L. In each one, use the side-alternating colour word, beginning at h,
`A C B A A C B C`.
Include internal edges `02,13,24,35,46,60`, where the indices are those of this cycle. At v6, between opposite C ports v5 and v7, place a private link path v5–a–b–v7 with fresh R vertices a in A and b in B, both cross-adjacent to v6. The seven nonhub centers now forbid their local pair in order:
`11,00,11,00,11,00,11`.
Hence the two h-incidences cannot both be on: if the initial one is on, the seven constraints force 0,1,0,1,0,1,0 successively along the cycle. Equivalently each cycle forces at least one of its two C ports at h to be off.

At h, add two fresh R vertices a_H in A and b_H in B, cross-adjacent to h, with an internal edge a_H-b_H. Join both C ports of cycle 0 to a_H, and both C ports of cycle 1 to b_H by internal edges. Thus if one C port of cycle 0 and one of cycle 1 are off, both marked hub spokes are forced on, contradicting their AB edge. The two return demands cannot coexist.

The cross graph is two eight-cycles sharing h with just pendant auxiliary edges, so it has no four-cycle. Each side's internal graph is triangle-free: on L it is two squares meeting at h; on R it is two paths (through the cycle's v1,v3,v5,a,b,v7) with a shared connector whose two endpoints attach to the terminal pairs on the respective paths. In particular a K4 is impossible entirely in a side, as 3+1, or as 2+2 (the last would need a cross four-cycle). Counts are directly reproducible from the edge data below; among the 23 triangles are the fourteen cycle constraints (at each v6 the indirect clause occupies three triangles rather than one), four direct hub port constraints, and the one hub AB constraint.

## This is a repair obstruction, not a conjecture obstruction

The host uses only two colours on L, hence is properly five-colourable, enough for #151 by the known pentagon palette. Thus the certain statement here is existence of a repair on the same vertex graph after changing the palette, not an obstruction for all possible colour choices.

The transferable arithmetic lesson is exact: each loop returns just a one-bit requirement and each pair of local ports has three states, but shared internal witnesses can make the two requirements incompatible. Replacing the label of which return used a marked neighbor by just the number of off ports would lose the contradiction.

## Labelled witness (JSON)
V records [vertex, side (0=L), colour]; X are cross edges; I are internal edges.
```json
{"V":[["h",0,"A"],["0-1",1,"C"],["0-2",0,"B"],["0-3",1,"A"],["0-4",0,"A"],["0-5",1,"C"],["0-6",0,"B"],["0-7",1,"C"],["0-a",1,"A"],["0-b",1,"B"],["1-1",1,"C"],["1-2",0,"B"],["1-3",1,"A"],["1-4",0,"A"],["1-5",1,"C"],["1-6",0,"B"],["1-7",1,"C"],["1-a",1,"A"],["1-b",1,"B"],["aH",1,"A"],["bH",1,"B"]],"X":[["h","0-1"],["0-1","0-2"],["0-2","0-3"],["0-3","0-4"],["0-4","0-5"],["0-5","0-6"],["0-6","0-7"],["0-7","h"],["0-6","0-a"],["0-6","0-b"],["h","1-1"],["1-1","1-2"],["1-2","1-3"],["1-3","1-4"],["1-4","1-5"],["1-5","1-6"],["1-6","1-7"],["1-7","h"],["1-6","1-a"],["1-6","1-b"],["h","aH"],["h","bH"]],"I":[["h","0-2"],["0-1","0-3"],["0-2","0-4"],["0-3","0-5"],["0-4","0-6"],["0-6","h"],["0-5","0-a"],["0-a","0-b"],["0-b","0-7"],["h","1-2"],["1-1","1-3"],["1-2","1-4"],["1-3","1-5"],["1-4","1-6"],["1-6","h"],["1-5","1-a"],["1-a","1-b"],["1-b","1-7"],["0-1","aH"],["0-7","aH"],["aH","bH"],["bH","1-1"],["bH","1-7"]]}
```

## One-sided palette repair on the same split

Keep A–B internally on L, but switch the kept pair on R to B–C. In the displayed order X, the feasible word is `0101010010010101001010` (1 means keep). Equivalently, in both cycles select 1–2, 3–4, 5–6, and 6–a, then add h–a_H at the shared hub. Checking the 23 triangles directly, every one has one or two selected edges. No other pair-choice obstruction exists in this fixed split: exact 2-SAT on all nine choices is satisfiable except when both sides keep A–B. Thus the scale-8 rotation is repaired by changing just one side's designated pair, with all vertices and physical contacts unchanged.
