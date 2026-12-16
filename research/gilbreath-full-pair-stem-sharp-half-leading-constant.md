# The long full-mask stem has sharp leading cost ½ J log J

Combine the [exact two-pair capacity of large wheels](gilbreath-large-prime-full-masks-exact-two-pair-capacity.md) with the straight-run and two-block bridge idea in the [seminar thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797446512934809). Let L(J) be the shortest shared stem, measured in individual gap entries, which realizes exactly J disjoint minimal forbidden pairs of optional width-eight **full** continuations, with no parallel backgrounds. The original (50,10)^4, 210^8 stem can be kept as the first two blocks, and every local first hit in the extended stem and each continuation can be required. Then
```
L(J) = (1/2 + o(1)) J log J.
```
This is a synthetic wheel theorem, not a result about consecutive primes.

## A wheel can be prepared in p+O(1) gaps

At a large prime p fix H={3,5,10,12} relative to the original seam and use the optional mark pairs (2,1) and (3,5). They witness exactly two disjoint forbidden pairs once the stem visits every residue outside H and returns to 0. The original prefix is already disjoint from H for p>4096.

From a safe residue x to any safe residue y, there is a two-block full bridge preserving H. Put D=(y−x)/8 modulo p. Use steps e and D−e; their combined displacement is y−x. Their interior addresses are
```
x+j e                      (1≤j≤8),
x+(8−j)e+jD                 (1≤j≤7).
```
Each listed address excludes at most |H| values of e, and y is safe by choice. So at most 60 residues are excluded; a bridge exists at the selected primes. Zero or negative step *residues* are permitted: the actual gap mark will be positive and much larger via CRT.

In the representatives 0,…,p−1, split the complement of H into at most five intervals. Bridge to the first point of each interval, use full +1 blocks for as many complete groups of eight remaining addresses as fit, then use bridges to reach the at most seven leftover addresses. Return to 0 by one final bridge. All visits stay outside H and every safe address is visited. Only O(1) blocks are bridges; the straight runs use at most p gap entries. Thus the total is p+O(1) individual gaps, with an absolute constant independent of p.

## Reuse those physical slots at all primes

Choose the first ceil(J/2) primes above 4096. For each prepare the preceding local schedule, padding it by zero-step blocks after its return to 0 until all schedules have the same length. By CRT each slot can be one actual mark of the form 10+40t with the prescribed residue at all chosen primes, divisible by 3, and stationary at every other prime up to the total address count. At 2 and 5 it is already stationary. Make the marks successively greater than twice their predecessor so the local first-hit rule holds at each seam. At each selected prime, assign its up to two optional pairs the marks above and park all other optional alternatives at zero; again CRT produces their physical positive marks and preserves the final first hit. With one pair left over, marks (2,1) alone cover H and no singleton does. Thus all undesired conflicts are absent. The largest selected prime is (1/2+o(1)) J log J by the prime number theorem, and the straight-run packing incurs only O(1) additional gaps beyond it.

Conversely a forbidden pair can fail only at p≤L+17, since the stem contributes at most L+1 addresses and the two alternatives at most sixteen more. Outside finitely many small primes each wheel witnesses at most two of the disjoint pairs with no hidden transversal obstructions. Hence J≤2π(L+17)+O(1), giving the matching lower bound. The leading constant is for full continuations; it need not apply when alternating optional branches are allowed.
