# Breaker can prevent Snaky through the ninth Maker move

**PROVED by finite exhaustion.** From the empty infinite square lattice, Breaker can prevent completion through all nine of Maker's first moves. The straight consecutive triomino is the unique three-stone position which can force completion with six more Maker turns and an empty Breaker set. Either eligible two-stone start can be defended before that triomino becomes dangerous.

Use the infinite square lattice, ordinary alternating play, single free-cell moves, and the eight rotations and reflections of the six-cell Snaky. At a position with at most $k$ initial Maker stones, give Maker exactly $9-k$ further turns, with Breaker to move next. The counts here are for inclusion-minimal sets that win with no earlier Breaker stones. Each candidate strategy carries any earlier Breaker stones through the actual minimax. The [eight-move result](SNAKY-EIGHT.md) gives the two- and three-turn residual tests employed here.

## The physical fork bounds the early play

**PROVED.** Suppose a nonterminal Maker position wins by the ninth Maker move. Against a Breaker who always blocks a lone immediate winning cell, there must be a point just before a Breaker turn with two distinct unblocked winning cells. This occurs with at most eight Maker stones. Let $E,F$ be the two physical target copies. Their two missing cells $a,b$ must belong to $E\setminus F$ and $F\setminus E$, respectively. Otherwise a cell would have to be both vacant and already occupied. The pre-fork contains
$$
             (E\setminus\{a\})∪(F\setminus\{b\}).
$$
This set has size $10-|E∩F|$. Distinct copies overlap in at most four cells, so a pre-fork of size at most eight requires overlap 4, 3 or 2. Anchoring one copy, aligning one of its cells with each cell of each orientation of the other, and taking all legal choices of $a,b$ gives exactly **19, 52 and 419** such sets at sizes 6, 7 and 8 up to translation and square symmetry.

At $k=6$, the first pre-fork occurs after at most two more Maker placements. Consequently the starting position contains every cell but at most two of one of these sets. Removing precisely two in all ways gives 81, 333 and 2,294 candidate seeds of sizes 4, 5 and 6. This includes a subset when fewer than two cells are absent. Add an already completed Snaky separately. For a seed $K$, put $s=6-|K|$. Every live target requires three starting stones and consequently contains at least $3-s≥1$ points of $K$. Every useful spare stone therefore belongs to a copy meeting that many points of $K$. Enumerating up to $s$ spare stones from this finite union is complete. Testing the resulting positions by the exact three-turn minimax gives the first row below.

## A detached group needing all remaining turns

**PROVED for the states used below.** At charges $k=5,4$, set $t=9-k$ and $m=6-t$. A winning position must contain a one-cell deletion $K$ of a minimal core from the next row: after an ineffective Breaker turn, its first Maker placement must reach such a core. If the core is present already, the same condition holds. Put $s=k-|K|$. The computed core sizes give $s≤m$. A live target needs at least $m$ starting stones.

When $s<m$, each live copy meets $K$ in at least $m-s$ cells. It suffices to add spare cells from the union of these copies. When $s=m$ one must also allow a live copy supported entirely by spare stones. Let $D$ be the union of **all** copies touching $K$. Include all augmentations using at most $s$ points of $D\setminus K$. Additionally include each group of $s$ spare stones in a single Snaky copy that meets $D$. These two finite lists cover every new minimal winning position.

To see the last assertion, suppose an effective spare lies outside $D$. A live copy containing it must avoid $K$, hence must contain all $s=m$ spare stones, denoted $G$. Such copies exist only when the full spare budget is used. If any copy containing $G$ meets $D$, the second list includes $G$ in full. Otherwise the union $V$ of all copies containing $G$ is disjoint from $D$. Any viable target now either meets $K$ and lies in $D$, or contains all of $G$ and lies in $V$. The second region cannot convert a loss on the first into a win. Completing there consumes **all** $t$ remaining Maker placements, and even after $t-1$ placements there are only five Maker cells there. Since two distinct Snakies share at most four cells, five stones support at most one completion cell. Breaker can follow its defense for $K$ throughout, treating excursions into $V$ as passes. Only on the last Breaker turn, if every previous new Maker stone went into $V$, need Breaker block the single completion there. On that occasion $K$ still has only three stones, so the last Maker move cannot win in $D$. This also covers spare stones that belong to no live target by simply omitting them. The model allows arbitrary displacements of $G$.

## Exact finite layers

After the locality reductions, keep all earlier Breaker stones on residual targets and apply minimax. A proposed next Maker move can be discarded if even removing all previous Breaker stones leaves it outside the next row's winning cores. Once $k≤3$ there can be unattached viable copies which touch none of the initial stones. At these early levels the replay instead builds its finite reply support from the eligible next Maker moves and their recursively computed continuation supports. It uses this reduction only when every next-row core has exactly $k+1$ stones. In that case an eligible move extends the *entire* current position, so no unattached copy can introduce another winning first move.

| Charged turns | Remaining turns | Candidate counts by actual size | Minimal winning counts by actual size |
|---:|---:|---|---|
| 6 | 3 | 81 of size 4, 3,940 of size 5, 124,053 of size 6 | 2 of size 4, 28 of size 5, 297 of size 6 |
| 5 | 4 | 4 of size 3, 190 of size 4, 11,084 of size 5 | 7 of size 4, 152 of size 5 |
| 4 | 5 | 11 of size 3, 1,720 of size 4 | 28 of size 4 |
| 3 | 6 | 21 of size 3 | 1 of size 3 |
| 2 | 7 | 2 of size 2 | none |

The winning triple is $(0,0),(1,0),(2,0)$ in Cartesian coordinates. A two-stone position must therefore be a consecutive pair or have one intervening cell on a row, up to symmetry. For the gap pair $(0,0),(2,0)$ Breaker occupies $(1,0)$, removing its only winning triple extension. For the consecutive pair $(0,0),(1,0)$ Breaker occupies $(-1,0)$. The only remaining eligible Maker placement is $(2,0)$. The complete six-turn minimax on this triple **with the prior block retained** is a Breaker win. The two-stone result grants Breaker no existing stones. Any earlier actual Breaker stones only strengthen the defense; if the prescribed reply is already occupied by Breaker, a fresh irrelevant move preserves it.

To reproduce the finite calculations, including both remote-group cases and both explicit opening defenses:

```sh
python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/check_snaky_nine.py
```
