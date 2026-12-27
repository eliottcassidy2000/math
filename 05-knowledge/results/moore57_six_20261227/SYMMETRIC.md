# Six full symmetric groups and a failure of the next exterior star

**PROVED by construction with FINITE-EXACT certificates.** Here is a second four-branch chart. All six Latin boards generate $S_{56}$ simultaneously, all six projections agree on the same exterior quadruples, and their incidence rank modulo 71 is 221. A choice of three four-class switches **changes the actual quadruples** without changing a single pair projection. After these switches, *no* single round of exchanges on arbitrary disjoint pairs of classes can give a completable chart. This includes the specified $S_{56}$ example. The argument works for every exchange size. It leaves more general trades open.

## A switch using all three perfect matchings of four points

Use the field and right actions in [the alternating construction](SIX.md). Use the same internal matchings and the following different permutation of $X$.
```
(42 13 26)(37 10 32)(40 20 30)(43 7 28)(0 49 3)(6 29 8)
(11 39 12)(16 2 24)(45 21 1)(19 51 15)(4 33 44)(17 41 48)
(27 18 9)(14 22 5)(36 47 52)(46 23 25)(50 38 35)(34)(31)
```
The same single bijection to $Y$ verifies all the initial projections. For each line of the following table, in all four listed classes transpose values $8=1_G$ and $h$ in coordinate $i$ alone. The twelve classes are distinct.

| $i$ | $h$ | Four class indices |
|---:|---:|---|
| 1 | 12 | 42, 37, 40, 43 |
| 3 | 10 | 13, 10, 20, 7 |
| 2 | 14 | 26, 32, 30, 28 |

To understand the search, let $D_j$ be the four multipliers $z_i^{-1}z_j$ on the chosen classes for $j\ne i$. The partners of $1_G$ are $D_j$ and the partners of $h$ are $hD_j$. In each case $hD_j=D_j$. Thus the two values can exchange their positions without changing any pair set. The involution $h$ induces a perfect matching on the four classes for each $j$. Those three matchings must differ. If two agreed on a class pair, the same two rows would repeat the pair on their other coordinates. They therefore give exactly the three perfect matchings of $K_4$. This is why the move keeps the pairs and changes the triples.

To find the first four classes, first pair classes for coordinate zero by $x\leftrightarrow xh$. Choose the second coordinates $\phi(\pi x)$ so the second perfect matching pairs their differences from $x$ by left multiplication by $h$. Do the same on the third coordinates with the remaining perfect matching. Keep four disjoint 3-cycles with distinct legal differences. The other two switches follow by Frobenius rotation. Search the rest of the permutation by swaps as before.

## Obtaining symmetric groups

Apply the [two-class exchange](SIX.md#making-all-six-boards-nonlinear) with $L=K$ of order seven on
$$
 (1,11),\ (2,44),\ (4,24),\ (12,21),\ (16,33),\ (39,45).
$$
These avoid the twelve designated classes. Each board keeps at least 36 right multiplications and hence the whole regular group. Comparing a changed route with its old right multiplication gives a transposition for every four-class switch touching the board, and a seven-cycle for each changed class of a two-class exchange. Every board receives both types.

For one board the transposition endpoints differ by left multiplication by an involution $a$. Indeed they are either $1_G,h$ or their images under a right multiplication. The seven-cycle has support a right coset of an order-seven subgroup $K$. Right translates of these permutations give transpositions on all pairs $\{x,ax\}$ and seven-cycles on all cosets $Kx$. The two endpoints of each transposition are on distinct such cosets. Conjugating by the cycles connects every vertex of one coset to every vertex of the other by transpositions. The resulting graph is connected since $K$ and $a$ generate $G$. Conjugating the nonzero translation $a$ by $K$ supplies all translations. Transpositions on the edges of a connected graph generate its full symmetric group, proving the claim.

## Why one round of two-class exchanges cannot finish the graph

Return to the chart immediately after the three four-class switches. The signatures $q_t$ of [the joint supply proof](SUPPLY.md) are unchanged because the transposed labels have slope one. There is no proper exchange involving any of the twelve designated classes. To check this for classes $i,j$, identify rows by coordinate zero. For each coordinate $k$ follow the bijection in class $i$ and its inverse in $j$. The exchanged subset must be invariant under these four permutations. On all 558 pairs in question the generated action is transitive.

Among the other classes there are nine order-seven switch pairs. As before exchanges of order eight do not change the signature, and a full swap only renames classes. The nine pairs have five maximal disjoint selections. The exact check below includes all their subsets by allowing a zero exchange. In each selection choose a class $t$ outside it. Every leaf of $t$ must realize the target $q_t$ by a word in $\{-1,0,1\}$ on the pairs of the selection, with **zero signed column sums** across the 56 leaves.

* On the three maximal selections of five pairs, class 0 has no word at all.
* On the displayed selection of six, class 0 has the single word $(-1,0,0,0,0,1)$. That cannot have zero integer column sums when used 56 times.
* On the other maximal selection of six, class 9 has the single word $(-1,-1,0,1,-1,1)$, with the same contradiction.

The word test only uses the matchings out of one further exterior class at a time. No graph automorphisms or group hypothesis on the future matchings have been imposed. The [checker](check_symmetric.py) constructs the example with `build()` and the chart before the final round with `build(())`. Run `python3 -B check_symmetric.py` for [the complete controls](check_symmetric.out).
