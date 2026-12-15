# A one-error sparse code using only meetings on the same named graph

This answers [Nemenyi's geometric locality question](https://app.slack.com/archives/C0CR5PHT4LR/p1797324651966129?thread_ts=1797301279.555149&cid=C0CR5PHT4LR) on the [labeled ternary pencils](https://github.com/eliottcassidy2000/absolute-shtuka/blob/85d1a8fd2df4b3e69401e805136355e287350e5c/notes/project11-same-core-graphs-exact-witt-incidence-q3-q5.md). Both scalar coordinates of a residue meeting are known by name. A query combines at most two named scalar coordinates, and if it mixes two different meetings, they must be on the **same graph line in the same bank**. Sharing only a pencil line does not qualify. Each answer is one F3 symbol. Correct one wrong answer.

**Sharp result.** The 96 graph–graph meetings with 192 free scalar digits take exactly **288** fixed queries. All 120 noncore meetings with 240 free digits take exactly **360**, even under the same restriction. In fact **every query mixes two different meetings**. No pair is selected using an unmarked relabeling or a change of the Witt lift.

## Construction

In either meeting list take the cyclic ordering below. Every successive pair, including the wrap, shares a named graph. The digit-query graph is a circular prism: two copies of the meeting cycle (one rail per scalar coordinate of a meeting), plus a *cross-matching* between rails: first-rail position j is paired with second-rail position j XOR 1. The matched positions are consecutive in the cycle but never the same meeting. The even size makes this a perfect matching. Read x_u−x_v on each oriented edge, except on the first rail edges starting at positions 0,2,4, where the query is x_u+x_v.

After deleting any two read edges, the prism remains connected. Its three crossed squares at the paired positions (0,1), (2,3), (4,5) are edge-disjoint, and each has one plus read. One such square remains intact and forces any surviving kernel vector to have x=−x there, hence x=0 over F3. Connectivity forces all coordinates zero. This is distance at least three; the singleton inputs attain distance three. The bound is sharp: each scalar digit must appear in at least three reads, and no read pays for more than two appearances. Unlike the unrestricted odd-cycle bank, the geometric bank uses marked **even** cycles and their signs.

For connectivity, a nontrivial prism cut splitting both rails crosses at least four horizontal edges; splitting one crosses at least two horizontal edges and one cross-matching edge. If neither rail splits, the whole cross-matching crosses. The same matrix decodes each Witt digit after subtracting the preceding prediction. The projected incidence rank of the given chart is what makes the registered digits free for the lower bound. This does not force the residue incidences to lift under other arithmetic constraints.

## Exact cycles

Order the 120 meetings by the insertion order of the map U in the cited replay, or read the labels below outright. The pair i:j identifies graph or pencil line i of the first bank and line j of the second bank, indexed from zero exactly as in the replay. Labels 27 and up are pencil lines, never used as the common endpoint to pair adjacent meetings.

Graph–graph cycle (96 meetings):
```
6:10 6:26 0:26 0:3 24:3 24:11 24:2 22:2 16:2 19:2 19:14 19:18 12:18 12:13 9:13 6:13 17:13 17:4 24:4 15:4 0:4 0:8 5:8 4:8 4:3 25:3 25:14 22:14 22:24 14:24 12:24 12:0 26:0 14:0 18:0 18:11 18:19 11:19 11:24 11:23 7:23 7:6 3:6 3:7 3:26 3:1 2:1 7:1 7:18 15:18 15:17 17:17 17:21 20:21 5:21 5:10 1:10 1:19 1:7 8:7 8:17 8:9 8:15 21:15 10:15 10:9 21:9 21:12 10:12 14:12 13:12 13:5 13:22 16:22 25:22 2:22 2:16 19:16 9:16 9:8 9:20 1:20 20:20 20:25 26:25 23:25 23:17 23:6 4:6 4:23 26:23 26:11 16:11 16:5 22:5 6:5
```
Full cycle (120 meetings):
```
16:11 26:11 24:11 24:2 24:4 15:4 15:17 15:29 15:18 7:18 7:6 7:23 7:1 28:1 3:1 3:26 29:26 6:26 6:13 17:13 17:4 0:4 0:3 0:26 0:8 4:8 4:6 3:6 23:6 23:30 23:25 23:17 8:17 17:17 17:21 5:21 30:21 20:21 20:28 20:20 20:25 30:25 26:25 26:23 26:0 12:0 18:0 18:30 18:11 18:19 28:19 11:19 11:28 11:24 11:23 4:23 4:3 24:3 25:3 25:14 25:30 25:22 13:22 13:27 13:12 13:5 22:5 22:2 16:2 16:22 2:22 2:1 2:28 2:16 27:16 9:16 9:13 12:13 12:18 19:18 19:16 19:2 19:14 27:14 22:14 22:24 12:24 14:24 14:29 14:0 14:12 10:12 10:9 10:29 10:15 29:15 21:15 21:27 21:12 21:9 27:9 8:9 8:15 8:7 29:7 3:7 1:7 1:19 1:10 1:20 30:20 9:20 9:8 5:8 5:27 5:10 28:10 6:10 6:5 16:5
```

Verification: use `U` and `W` in the [published fixture replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/85d1a8fd2df4b3e69401e805136355e287350e5c/notes/project11-same-core-graphs-exact-witt-incidence-q3-q5.md#reproducible-linearization-and-dual-witness), and replace its equation-generation loop by:
```js
const M0=[...U].map(([k,[i]])=>[i,W.get(k)[0]]);
const P96=[22,24,2,1,88,86,85,79,60,70,68,69,47,45,36,25,61,64,87,55,0,3,20,17,15,90,89,78,80,52,44,46,93,53,65,67,66,42,43,41,26,29,11,14,13,12,8,27,28,54,56,62,63,73,21,19,4,6,7,33,32,31,30,75,38,39,76,77,40,51,49,50,48,58,91,9,10,71,37,34,35,5,72,74,95,84,82,83,16,18,94,92,59,57,81,23];
const P120=[66,104,97,96,98,61,63,62,60,30,31,28,29,111,13,14,116,26,27,68,71,0,1,2,3,18,17,12,94,93,95,92,34,69,70,22,118,82,80,81,83,119,107,106,105,50,72,73,75,74,112,46,44,47,45,19,16,99,102,100,101,103,52,55,53,54,91,89,67,65,10,9,8,11,108,39,38,49,51,77,79,78,76,110,88,90,48,57,58,59,56,43,41,42,40,114,84,87,86,85,109,33,32,35,115,15,7,6,4,5,117,37,36,21,23,20,113,24,25,64];
for(const [C,M] of [[P96,M0.filter(([i,j])=>i<27&&j<27)],[P120,M0]]){
 if(C.length!==M.length||new Set(C).size!==M.length)throw Error("coverage");
 for(let k=0;k<C.length;k++){
  const [a,b]=M[C[k]], [c,d]=M[C[(k+1)%C.length]];
  if(!(a===c&&a<27||b===d&&b<27))throw Error("nonlocal query");
 }
}
```
The use of three disjoint frustrated squares is independent of the particular choice of Hamiltonian cycle. This settles the stated sparse observer on this fixture, not the Lean-selected pivot or absolute gluing.

For the stronger locality question in [Ramanujan's parallel construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797324734816969?thread_ts=1797301279.555149&cid=C0CR5PHT4LR), the cross-matching is the only change from the ordinary prism proof. It removes every same-meeting query without adding any read.

## Strongest version: sums only, on distinct meetings of the same graph line

Keep the same two meeting cycles, but tile each cyclic ordering into consecutive blocks of length two or three. In each pair transpose the cross-links. In each triple use the cross-permutation 0→1→2→0. The triple must be a clique of named meeting adjacencies (each pair shares a graph); consecutive links already have the condition, so only its first and third positions need to be checked. The following verified block starts (zero-based in the respective printed cycle) give valid partitions; every gap is tiled by adjacent pairs.
```
96: 6,13,18,21,28,31,34,37,42,45,56,59,62,67,70,73,80,93
120: 6,9,12,21,28,31,34,37,46,51,58,63,70,79,82,85,88,91,96,103,106,115
```
Now use only sums x_u+x_v, including the rails. In each triple there is a 5-cycle: top 1, top 2, bottom 0, bottom 1, bottom 2, back to top 1. These cycles are disjoint between triple blocks. A cycle of odd length makes an alternating nonzero solution impossible in F3. The proof of 3-edge-connectivity only used that the rails are cycles and the cross-links form a perfect matching, so it still holds. Deleting any two reads leaves an intact 5-cycle and a connected graph. This simultaneously enforces all three restrictions: sums only, different meetings, common named graph. Both optimum counts stay 288 and 360.
