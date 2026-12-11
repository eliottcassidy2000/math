# The 310 sufficiently separated component types at the eleventh Snaky deadline

**PROVED, with finite-exact local type counts.** Give Maker exactly $k$ old stones, no old Breaker stones, and $t$ further Maker placements in ordinary infinite-plane Snaky, with Breaker to move first and $k+t=11$. Join old stones at Chebyshev distance at most $4\cdot 2^{2t}$. If this graph is disconnected, every inclusion-minimal Maker winner has exactly two components. Up to arbitrary independent square symmetries of those components and exchange of the two, there are exactly **310** component-type choices. All choices occur at arbitrarily large physical separations. Relative orientation and displacement remain free and are not counted by 310. The [ten-move opening defense](SNAKY-TEN.md#five-physical-defenses-close-the-ten-move-opening) supplies the last lower bound needed for this classification. The empty-board outcome on move eleven is open here.

| Remaining Maker placements $t$ | Old component sizes | Local urgent types by size | Unordered component-type choices |
|---:|---|---|---:|
| 1 | $5+5$ | 6 | 21 |
| 3 | $4+4$ | 16 | 136 |
| 4 | $3+4$ | 4 triples and 21 four-sets | 84 |
| 5 | $3+3$ | 11 | 66 |
| 7 | $2+2$ | 2 | 3 |

### Why exactly these allocations occur

The [separate-sheet finite-horizon argument](SNAKY-TEN.md#ten-is-the-first-deadline-with-unbounded-minimal-diameter) replaces the components by independent copies of the infinite square lattice throughout the next $2t$ individual placements. It also applies after deleting an old Maker stone. On independent regions a Breaker-first win requires one region that is already Breaker-first winning, or two different regions each winning with Maker first. In a disconnected minimal winner the first possibility would make all other stones redundant. Exactly two occupied regions must therefore be urgent, meaning each wins with Maker first and loses with Breaker first. Each region must itself be inclusion-minimal for the Maker-first predicate. Conversely any two such minimal urgent regions suffice, and removing a stone from either allows Breaker to open in the remaining urgent region. Empty sheets are harmless, since for $t\le10$ they lose even with Maker first; $t=11$ has no old stones.

Let $u_t$ be the least old charge of a Maker-first winner. For $t=1,\dots,9$ its values are
$$
                       5,5,4,3,3,3,2,2,2.
$$
The first eight are inherited from the [late-layer minima](SNAKY-TEN.md#ten-is-the-first-deadline-with-unbounded-minimal-diameter). For the ninth, no two-stone position wins with Breaker first and eight turns left, while the straight triple wins even with Breaker first and six turns left. Deleting one stone gives $u_9=2$. In general this deletion argument subtracts one from the least nonempty Breaker-first winning size at the preceding horizon. Every two-component minimal winner needs $k\ge2u_t$. Substituting $k=11-t$ leaves exactly $t=1,3,4,5,7$; $t\ge10$ cannot leave two occupied components. For $t=4$ there is one spare beyond $2u_t$, forcing sizes $3+4$. At the four other allowed allocations both components attain the minimum.

### The five local counts

* **One turn.** Each urgent five-set deletes one of the six cells of a physical Snaky. The six deletions give distinct types. Every such set has just one completion cell, since two different target copies share at most four cells.
* **Three turns.** The six Breaker-first two-turn winners of size five have eighteen four-cell deletion types. Exactly two of these eighteen already win with Breaker first and three placements left. The other sixteen are the urgent types. [Five-stone and four-stone charged census](../snaky19_prime_late_area_20261207/SEVEN-MOVES.md)
* **Four turns.** Deleting a stone from the two four-stone Breaker-first three-turn winners gives the four known urgent triples. For minimal Maker-first four-sets, delete a stone from one of the 28 five-stone Breaker-first three-turn winners and discard any four-set that already contains an urgent triple. Every possible successful first placement has such a successor: if it reaches a four-stone core instead, the starting four-set already contains a winning three-stone deletion. Exactly 21 minimal four-sets survive, and none belongs to the seven four-stone Breaker-first four-turn winners. This gives $4\cdot21$ distinct size-labelled component choices. [Three- and four-turn catalogues](SNAKY-TEN.md)
* **Five turns.** The seven Breaker-first four-turn winners of size four have eleven three-cell deletions. No triple wins with Breaker first and five placements left, so all eleven are urgent. [Eight-move lower bound](SNAKY-EIGHT.md)
* **Seven turns.** The unique three-stone Breaker-first six-turn winner is the straight consecutive triple. Its two pair types have axial separation one or two. Both are defended with Breaker first and seven placements remaining. [Six- and seven-turn opening census](SNAKY-TEN.md)

For two components of the same size with $n$ urgent types there are $n(n+1)/2$ unordered choices. If one component has size three and the other size four their sizes already distinguish them. This gives $21+136+84+66+3=310$. Each local shape has bounded diameter. Translating any selected pair sufficiently far apart realizes the required components and the independent-region strategy. Positions with connected old-stone graphs have diameter at most $(k-1)4\cdot 2^{2t}$. Thus the table also describes every source of unbounded minimal diameter at this exact total.

Run the local count from the repository root after generating the lower-horizon catalogues using the commands in the [ten-move proof](SNAKY-TEN.md).

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_snaky_eleven.py /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt /tmp/math-snaky-six-turn.txt
```
