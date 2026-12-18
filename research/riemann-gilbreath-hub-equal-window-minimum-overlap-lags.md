# Minimum separation of equal passing hub windows

Place two length-m windows at starts 0 and s in a physical tape of m+s cap-291 returns. Test each window against its own full depth-m individually permissive bank. The two banks may choose *different* phases even for the same prime. No conditions are imposed on the whole long tape. Then the smallest positive separation is **2** for m=8 and m=9, and **6** for m=10. For m=10 every remaining overlapping separation s=6,7,8,9 works. This extends the [impossible adjacent eight-window overlap](https://github.com/eliottcassidy2000/math/blob/53e94f00c83735a1dd4e00f1290e4cd784a8a0d7/research/gilbreath-hub-nine-eight-repair-multiplicity-and-incompatible-overlap.md) and is distinct from the [cross-depth window deck](https://github.com/eliottcassidy2000/math/blob/ac31a50085e4d6b613693063fcbba61b79d1dc84/research/hardy-gilbreath-hub-crossing-joint-window-deck.md).

Thus two passing ten-windows cannot share five or more returns, but they can share exactly four. The failure is not by any pair of named prime guards: direct pair box intersection checked that every left guard and right guard individually coexist at all forbidden separations in the table.

## Certificates

Notation p@s means prime p tested on the window starting at return offset s, zero-based. The following are inclusion-minimal inconsistent certificates (not claimed minimum cardinality):
```
8,1: 251@0 311@0 251@1 311@1 293@1 419@1
9,1: 349@0 349@1 337@1
10,1: 293@0 419@0 293@1 389@1
10,2: 293@0 257@0 389@0 419@0 359@0 317@0 293@2 307@2
10,3: 293@0 419@0 307@0 293@3
10,4: 307@0 293@4 419@4
10,5: 293@0 419@0 337@5
```
Shortest-spacing witnesses:
```
8,2: 37,75,49,4,86,28,92,25,9,25
9,2: 36,24,39,96,5,89,3,35,93,2,7
10,6: 74,36,15,30,0,75,17,3,26,102,40,72,26,3,21,6
```
For the other passing spacings checked, raw offset witnesses are:
```
8,3: 41,75,0,40,23,13,27,98,1,3,26
8,4: 40,75,3,72,50,4,84,28,86,13,9,24
8,5: 40,3,75,72,14,40,75,25,39,14,1,3,25
8,6: 37,27,12,27,86,13,46,27,75,72,14,1,3,26
9,3: 72,24,3,72,24,29,87,2,83,15,26,6
9,4: 37,96,3,63,72,98,3,47,32,5,87,2,7
9,5: 72,24,27,72,2,41,24,29,78,0,5,15,8,7
9,6: 37,60,27,24,0,5,75,68,35,96,0,5,3,8,104
10,7: 74,0,3,102,24,39,14,29,72,15,102,40,72,86,15,12,6
10,8: 5,72,0,102,40,72,86,15,50,6,3,102,1,39,14,29,12,6
10,9: 74,0,3,102,25,39,14,29,72,53,0,3,102,1,39,14,29,12,6
```

Start with the per-prime banks in `prepare(blocks,m)) from the [depth-30 replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). Pad each phase box by full menus off its window and shift its coordinates by 5s for the right window; do not intersect copies of a common prime until they have each selected a phase box. The packed implementation shifts by 15s bits. Run the same exact intersection witness search, with p@0 and p@s as distinct names. To shrink a failing bank, delete a constraint only when the remaining bank still fails; subsequent deletions cannot invalidate an earlier compatible deletion test, so the final core is inclusion-minimal. I verified every passing witness above directly using raw endpoint offsets in both windows. The counts only address wheel compatibility, not the occurrence of an actual prime run.
