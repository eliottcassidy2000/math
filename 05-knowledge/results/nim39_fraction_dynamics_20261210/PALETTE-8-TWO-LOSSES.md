# After the second erasure, 63 labels attain the absolute ceiling

**PROVED with finite-exact steps.** Keep the two swapped banks in degree eight and require perfect recovery after any one known noncore loss. Even with 255 labels the worst second loss leaves at most **248 of the 256 targets**. The smallest stable palette attaining 248 has **63 labels**. It can do more. For every pair of losses it can decode **every target still decodable with the full alphabet under those losses**.

Start with [the exact 43 theorem](../../../research/frobenius_degree_eight_robust_swapped_palette_exact_43_20261214.md) and the [two-long-orbit obstruction and knight observation](PALETTE-8-KNIGHT.md). Use one fixed normal basis, with orbit names the smallest decimal masks. A loss disables the orbit containing the erased label. The decoder can be chosen afresh after observing the losses. The compulsory core consists of orbits 85 and 255. It supplies three labels. In a union $S$ of surviving orbits, let $D$ be the four-bit repeated words. The exact number of usable targets is
$$
 f(S)=|(S+S)\setminus D|+|(S\cap D)+(S\cap D)|.
$$
Here addition is XOR. A decoder must respect the fixed field of each target. Selecting a pair on one representative suffices on each orbit, with the usual swap and rotation, and the core handles degrees one and two.

## The missing eight and the price of protecting everything else

The three short orbits are 17, 51, 119. Only 17 and 119 have odd four-bit trace. Removing both destroys all eight odd-trace targets in $D$. With only the core left inside $D$ the loss is even worse, since the core can sum only to four targets. Thus **all three** short orbits are necessary for the 248 guarantee. Indeed if there are at most two, erase them all.

Here is a nested witness, with entries denoting entire orbits.

| cost | core | short | long |
|---:|---|---|---|
| 43 | 85, 255 | 17, 119 | 1, 7, 21, 91 |
| 63 | 85, 255 | 17, 51, 119 | 1, 3, 5, 7, 21, 91 |

For the second set, all nine single deletions and 35 of the 36 double deletions give 256. The pair 17 and 119 gives 248. The full alphabet contains this witness, so this also pins down exactly the ceiling for each pair in the full field. A loss outside the witness has no effect on it.

**Lower bound even without the perfect single-loss condition.** Five long orbits cannot suffice. Among the $\binom{30}{3}=4060$ triples adjoining all 15 nonzero short and core labels, just 1,120 score at least 248. Only 616 four-sets have all their triples in this list, and **no five-set** has all its four-subsets there. Erase the complement of a failing triple. Fewer long orbits could be enlarged to five. This proves the lower bound $15+6\cdot8=63$.

## The complete intermediate frontier

**FINITE-EXACT.** Require the perfect first loss throughout this table. For each feasible size through 63, maximize the minimum score after a second noncore loss. Counts are before identifying normal bases. At sizes $3\bmod8$ take 17 and 119. At sizes $7\bmod8$ include 51 too. There are no other profiles since the two odd short orbits are mandatory for single-loss protection.

| size | best guarantee | sets attaining it | example long orbits |
|---:|---:|---:|---|
| 43 | 176 | 64 | 1, 7, 11, 55 |
| 47 | 176 | 64 | 1, 7, 11, 55 |
| 51 | 240 | 192 | 1, 5, 11, 21, 47 |
| 55 | 240 | 320 | 1, 3, 11, 39, 47 |
| 59 | 244 | 58,144 | 1, 3, 5, 7, 21, 91 |
| 63 | 248 | 77,760 | 1, 3, 5, 7, 21, 91 |

The last four labels pay precisely for the repeated even words unavailable from the core alone. The 59-label example already protects every degree-eight target after two losses. Of the 63-label optima, **9,568** attain the full-alphabet result for *each* pair. Every one of the 168 optimal size-43 sets extends to one of these stronger 63-label sets. The numbers of extensions are 50, 62, 80, 92 and 100 for respectively 64, 64, 8, 24 and 8 of the starting sets. Conversely 3,264 of the stronger sets contain no optimal size-43 set.

The finite proof works in layers. For $k$ long marks, tabulate scores on every $(k-2)$-set with all short marks. For each $(k-1)$-set require all its subsets to meet the candidate floor, full coverage without a short loss, and at least the floor with any single short loss. Test $k$-sets only if every immediate subset survived. Check the remaining single and double short losses directly. All omissions have a specific failing loss pattern, so a higher optimum cannot be pruned. Losses in one orbit reduce to a single deletion.

## A construction from a single invertible board

**PROVED.** Regard eight-bit words as polynomials in rotation $R$ modulo $R^8+1=(R+1)^8$. This is the ring of circulant operators, separate from multiplication in the field of labels. An odd-weight word $x$ is a unit. Multiplication by $x$ commutes with rotation, preserves every fixed subfield as a binary space, preserves the core as a set and transports all XOR decompositions, including those after loss. Thus **any odd word can be the generator** in this construction.

Take $U=1+R+R^2$. Starting with $x$, iterate this three-site XOR around the ring. Keep the first four words and all their rotations. They are the four distinct long orbits of $x,xU,xU^2,xU^3$, since the corresponding orbits for $x=1$ are $1,7,21,91$ and $U^4=R^4$. Add the core and both odd short orbits. This gives the first witness transported by $x$. Adjoin the short orbit 51 and the rotations of $x(1+R),x(1+R^2)$ for the second. Those two new words are the same binary difference at separations one and two. The [ordinary board scan with a knight edge](PALETTE-8-KNIGHT.md#the-board-that-records-a-frobenius-orbit) reads any of these labels unambiguously.

**FINITE-EXACT symmetry count.** There are $128/8=16$ units up to rotation. Every square in this quotient is 1 or 21, since squaring folds the halves together and leaves an odd four-bit word on even positions. The four cyclic subgroups of order four are
$$
 (1,7,21,91),\quad (1,11,21,47),\quad
 (1,13,21,61),\quad (1,21,31,37).
$$
All sixteen cosets among the four subgroups give optimal 43-label sets. Any prescribed odd word belongs to four of these and to 42 of the 168 optima in total, by transitivity. Under all commuting basis changes the 168 optima form 16 classes, four of size 4, five of size 8 and seven of size 16.

The [63 probes on a closed knight tour](KNIGHT.md) are a separate minimum on arbitrary boards. The link here is the actual circulant map and its missing bit. The two minima count different objects.

Run **python3 -B palette_8_two_losses.py** in this directory for the [standard-library exhaustion](palette_8_two_losses.py), which uses the [fixed-field score](palette_8_knight.py).

