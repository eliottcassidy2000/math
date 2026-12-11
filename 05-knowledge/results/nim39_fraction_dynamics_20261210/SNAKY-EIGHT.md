# Breaker can prevent Snaky through the eighth Maker move

**PROVED by finite exhaustion on the infinite board.** In the ordinary alternating Maker–Breaker game on the cells of $\mathbb Z^2$, Maker plays first, both players claim one unoccupied cell per turn, and Maker seeks any translate, rotation or reflection of the six-cell Snaky. From the empty board, Breaker can prevent completion on all of Maker's first eight moves. In fact, after the third Maker move, even granting Breaker no previous stones leaves no winning three-stone position with five Maker turns remaining.

The mechanism is a finite list of winning four-stone positions. Their three-stone deletion shadow has eleven shapes. In a common canonical orientation, the cell immediately left of the origin defends **all eleven**. The proof handles surplus Maker stones that could have been placed arbitrarily far away. [Inherited geometry of the nineteen six-stone forks](../snaky19_prime_late_area_20261207/SNAKY.md)

## Marking the remaining time

Write $k$ for the number of Maker turns charged so far and set $t=8-k$. For counting minimal winning sets, allow the actual Maker set $M$ to have size *at most* $k$, keeping $t$ fixed when a redundant stone is deleted. Breaker plays next. A completed copy has already won. For a fixed $t$, adding initial Maker stones or removing Breaker stones can only help Maker.

Call a physical Snaky copy $E$ live when $|E\setminus M|≤t$ and it misses the current Breaker set $B$. Every possible terminal target in the remaining turns is among the live copies. After a new Maker stone, a previously over-budget copy stays over-budget because both its deficit and the time budget decrease by at most one and exactly one, respectively. A Breaker reply outside all live residuals has the same effect as a pass. An irrelevant Maker move can be replaced by any free live cell without reducing Maker's chances, by monotonicity. Thus for each $k$ used below all searches are finite once the possible live copies have been identified. At $k≥3$ each live copy meets $M$, so all can be listed by anchoring a Snaky cell at each current Maker stone.

**The two- and three-turn tests.** After deleting blocked copies, retain their residuals $E\setminus M$. With two Maker turns left, form a family $T$ consisting of each residual singleton and the three-cell union of every two distinct intersecting residual pairs. A singleton supplies a direct completion. In a three-cell union, playing the common cell produces two distinct next-turn completions. With Breaker to play first, Maker wins exactly when $T$ is nonempty and its total intersection is empty, with a previously completed copy counted as an empty support. Indeed, a first block $b$ spoils a tactic exactly when its support contains $b$. When there is no surviving singleton, the only way to win after one Maker placement and one intervening Breaker move is to create at least two residual singletons.

For three turns, consider each candidate first Maker cell $x$ as a response to the first Breaker cell $b$. Compute the two-turn tactic family at $M∪\{x\}$ with prior blocks retained. The response works against $b$ precisely when $b≠x$ and the tactic supports avoiding $b$ form a nonempty family with empty intersection. Maker wins exactly when every first Breaker move admits some such $x$. A block outside the union of those supports and $\{x\}$ cannot spoil that response. This finite-support test handles all placements of Breaker's first stone.

## Enumerating every possible initial support

At $k=5,6$, a live copy contains at least $6-t=k-2$ current stones. Fix one such copy as the reference Snaky, and fix any $k-2$ current stones $F$ in it. Every other live copy contains at least $k-4$ members of $F$, since at most two initial stones lie outside $F$. List all copies meeting that many points of $F$, and put their cells in $D_F$. A stone outside $D_F$ is irrelevant to every target and can be dropped at fixed time budget. Thus it suffices to augment $F$ with zero, one or two cells of $D_F\setminus F$. Exhaust these possibilities up to translation and square symmetry and retain only inclusion-minimal winning sets. Every winning set in the original infinite problem contains a transformed copy of a retained core.

| Turns charged $k$ | Remaining turns | Candidate counts by actual size | Minimal winning counts by actual size |
|---:|---:|---|---|
| 6 | 2 | 14 of size 4, 377 of size 5, 5,873 of size 6 | 6 of size 5, 66 of size 6 |
| 5 | 3 | 11 of size 3, 511 of size 4, 13,690 of size 5 | 2 of size 4, 28 of size 5 |
| 4 | 4 | 4 of size 3, 190 of size 4 | 7 of size 4 |
| 3 | 5 | 11 of size 3 | none |

For the four-turn row, a winning $M$ must contain a deletion of a five-turn-charged winning core: after an irrelevant first block Maker must reach such a core. If the core was already contained in $M$, it still contains one of these deletions. The deletion has size three or four. A size-four deletion leaves no spare, and a size-three deletion $K$ has at most one spare $z$. A live copy now needs at least two old stones. If $z$ belongs to no copy touching $K$, then it belongs to no live copy and can be dropped. This yields the 194 candidates. A prospective fourth or fifth Maker move can be discarded if the resulting set contains no winning core in the next row, even after all Breaker stones are removed. If the next core is already present, the replay permits every free live cell.

For each remaining option, the minimax retains all prior Breaker stones lying on the child's live residuals, and tests each first Breaker reply there and the prospective Maker cell itself. Every other first reply leaves that particular response unchanged. The intersection of the sets of replies defeating each response is empty exactly when Maker can force a win. This uses the exact two- and three-turn physical tests as its base.

## A single reply for all eleven triples

Use ordinary Cartesian coordinates $(x,y)$. The origin is the first stone in row-major order after translating it to zero. Among the eight orientations choose the lexicographically least sorted list of $(y,x)$ pairs after that translation. In this convention the seven four-stone winners are

```text
(0,0) (1,0) (2,0) (3,0)
(0,0) (1,0) (2,0) (-1,1)
(0,0) (1,0) (2,0) (1,1)
(0,0) (1,0) (2,0) (1,2)
(0,0) (1,0) (-2,1) (-1,1)
(0,0) (1,0) (-1,1) (-1,2)
(0,0) (-2,1) (-1,1) (-1,2)
```

All three-stone positions outside the deletion shadow of these seven lack a winning fourth Maker placement even if Breaker passes. For each of the eleven canonical triples in the shadow, the replay fixes Breaker's first reply to $(-1,0)$ and checks every eligible fourth Maker placement with that block carried forward. None wins the remaining four turns. Additional earlier Breaker stones preserve this defense. If $(-1,0)$ is already occupied by Breaker, any fresh irrelevant cell suffices for this turn. No Snaky can be completed in three Maker moves, so this gives the empty-board lower bound.

The board is infinite throughout; the lists enumerate supports by target incidence. The horizon ending on Maker's ninth turn would introduce additional live targets, including disjoint targets seeded by different subsets of the same Maker position.

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_snaky_eight.py
```
