# Breaker can prevent Snaky through Maker’s tenth placement

**CORRECTION — connected six-stone census, 2026-12-11.** The four-turn generator missed the horizontal six-set $\{0,1,2,10,11,12\}$. The graph joining stones at distance at most eight is connected, yet the two triples have disjoint tactic supports. Each can extend to a winning four-set if Breaker opens at the other end. Every proper subset loses. The count 7,454 is **REFUTED**. Adding all nearby urgent-triple pairs gives 13,145 six-stone winners, with 5,691 newly recovered. The old five-turn deletion-seed count and early applications are **SUPERSEDED**. Rechecking every five-stone position whose options could change recovers the 687 five-sets and restores the diameter-based radii 11 and 13. The older five-turn 28 four-sets have independent support from the ninth-deadline proof. The disjoint-region theorem, first unbounded-diameter deadline, three-turn census, four-turn lists through five stones and general radius-16 reduction retain their proofs. The eighth- and ninth-deadline lower bounds were obtained independently. The replay now explicitly enumerates all in-range unions of two urgent triples, including cases whose old-stone graph is connected.

**PROVED by finite exhaustion on the infinite board.** From the empty square lattice, Breaker can prevent all eight orientations of Snaky through Maker’s tenth placement. In fact Breaker may put the first stone anywhere legal. After the second Maker stone, every pair is defended for eight more Maker turns, even if the earlier Breaker stone is discarded. Five pair displacements require a specific first defense. The other pairs already lose with Maker to move. [Five physical defenses and the replay](#five-physical-defenses-close-the-ten-move-opening)

**PROVED.** Give Maker at most six initial stones, with Breaker to move and four Maker turns remaining, on the ordinary infinite Snaky board. Suppose the old stones fall into at least two components when cells of Chebyshev distance at most eight are joined. Every inclusion-minimal winning position of this kind is exactly **two separated triples**, each congruent to one of the four triples below. Every such pair wins. In particular two horizontal consecutive triples can be separated by an arbitrarily large distance and still form a minimal six-stone win. These gifted positions describe a different allocation of the same total of ten Maker stones. [Previous move-nine lower bound](SNAKY-NINE.md)

## Why two components can demand the first reply

Consider any finite remaining turn budget $t$ for a positional game, keeping only target copies which can still be completed in that budget and which avoid existing Breaker stones. Suppose the free cells on these live target copies split into disjoint regions, with each target's remaining cells entirely in one region. Write $M_i(t)$ for a Maker win in region $i$ in at most $t$ placements with Maker to move, and $B_i(t)$ for a Maker win with Breaker to move first.

**PROVED.** With Maker to move, the union is winning exactly when some $M_i(t)$ holds. With Breaker to move first, the union is winning exactly when some $B_i(t)$ holds or at least two different $M_i(t)$ hold. An already completed target counts as a win under either convention.

For the first claim, Maker can concentrate on a winning region. A Breaker move elsewhere is a pass there. If every region loses with Maker to move, Breaker responds in the region of Maker's latest placement using its individual defense. Even when Maker switches regions, each local history alternates correctly and receives at most $t$ Maker placements. A move completely outside all live targets is a pass. For the second claim, the first Breaker move can change the Maker-first outcome in only one region. If just one region is Maker-first winning and it is Breaker-first losing, open there with its refuting block and then use the response defense. When none is Maker-first winning, any fresh first block suffices. Adding further blockers never creates a Maker win.

The two side-to-move outcomes form a three-element addition rule. Give a region score 0 if it loses even with Maker first, 1 if it wins only with Maker first, and 2 if it also wins with Breaker first. The exact composite score is $\min(2,\sum_i s_i)$. More information survives if $c_i$ is the minimum number of arbitrary preliminary Breaker blocks that make Maker-first play safe for Breaker in region $i$, with infinity for an already completed target. The global minimum is exactly $\sum_i c_i$: a successful opening set must pay every local minimum, and their disjoint union followed by the response defense suffices. At a fixed deadline this explains why a pair of separated urgent components reinforces the attack.

For Snaky, a copy has Chebyshev diameter four. At $t≤5$, every live copy contains at least one old Maker stone. Collect the old stones into components at distance threshold eight. The union of copies touching one component is disjoint from the corresponding union for every other component: a point in both unions would give a pair of old stones at distance at most eight. This proves the required region hypothesis on the infinite lattice. Within a region with $s$ original stones the coordinate span is at most $8(s-1)$ along each axis, and every live target lies within four more cells. Thus for these late turns the component shapes up to translation, their separate earlier blocks and their two side-to-move outcomes give a finite representation. The absolute separation of independent regions can be discarded.

## Four urgent triples, ten unordered type pairs

In Cartesian coordinates the four triples are

```text
(0,0) (1,0) (2,0)
(0,0) (1,0) (3,0)
(0,0) (1,0) (-2,1)
(0,0) (1,0) (-1,1)
```

A region with at most two old stones cannot win with Maker to move and four turns remaining. Before the last placement it has at most five Maker stones, hence at most one completion cell since two distinct Snakies share at most four cells. Breaker always takes the lone completion. A three-stone region is Maker-first winning exactly when its first move reaches one of the two four-stone positions which win with Breaker first and three turns remaining. These two four-stone cores are the straight tetromino and the staggered pair of dominoes
$$
            (0,0),(1,0),(-2,1),(-1,1).
$$
Their deletion shadow consists precisely of the four triples displayed above. None of these triples wins with **Breaker** to move and four turns remaining. Both statements follow from the exact charged-four and charged-five rows of the [eight-deadline replay](SNAKY-EIGHT.md).

If a disconnected position is minimal, none of its regions can already be Breaker-first winning, since all exterior stones could then be omitted. The region theorem requires two Maker-first winning regions. With at most six stones available and at least three needed in each urgent region, this forces exactly two triples of the stated types. Conversely, on a pair of such triples Breaker's opening affects at most one. Maker extends the other to a four-stone winning core. Deleting any single stone leaves just one urgent triple, and Breaker can open there. This proves both necessity and minimality and gives ten unordered choices of triple types before physical orientations and offsets are chosen. At earlier deadlines the analogous late layers had finite lists up to translations and square symmetries. Here minimality itself no longer bounds the diameter.

## Ten is the first deadline with unbounded minimal diameter

**PROVED.** Over all allocations $k+t$ of the total Maker deadline between old Maker stones ($k$) and remaining placements ($t$), ten is the first total for which inclusion-minimal optimistic Breaker-first winning sets have arbitrarily large diameter. At that total the only allocation giving unbounded diameter is $k=6,t=4$.

Let $u_t$ denote the least number of old stones permitting a Maker-first win in $t$ placements. For $t=1,…,8$ these numbers are
$$
                  5,5,4,3,3,3,2,2.
$$
Indeed five old stones allow an immediate Maker win. For a later win, the first Maker placement must reach a Breaker-first winning position for $t-1$ placements; conversely deleting one stone from any such nonempty minimum yields a Maker-first starting position. The Breaker-first minimum for one turn is six: two distinct immediate completions need at least six old stones because target overlap is at most four, and the nineteen six-stone forks attain this. The Breaker-first minima for two through seven turns are respectively $5,4,4,4,3,3$, by the eight- and nine-deadline layers and monotonicity in time for the final upper bound. Also $u_9≥1$ by the empty-board nine-deadline result.

For completeness, sufficiently separated finite groups of old stones have exactly the same fixed-deadline game as those groups on independent infinite lattice sheets. With $r$ individual placements remaining, preserve the relative coordinate vector of every pair of named stones at Chebyshev distance at most $L_r=4·2^r$, and preserve the predicate of being farther away for all other pairs (points in different sheets have infinite distance). If the new move lies within $L_{r-1}$ of an old point, copy its displacement from the matching point. Any second nearby point must then have been within $2L_{r-1}=L_r$ of the first, giving consistency in both directions. Otherwise choose a point farther than $L_{r-1}$ from all previously named points on the matching surface. Either surface has infinitely many such sites. Occupancy and color are preserved. At the terminal threshold four this preserves every physical Snaky copy, including its orientation. Initially take the components of the old-stone graph at threshold $L_{2t}$, mapping each component to its own sheet with unchanged coordinates. The argument works after removing any one old stone as well. [General finite-horizon encoding](FINITE-BOARD.md)

If this graph is connected its diameter is at most $(k-1)L_{2t}$. If it is disconnected and the position is inclusion-minimal, no occupied sheet can already win Breaker-first by itself, and there must be at least two distinct Maker-first winning occupied sheets. For the deadlines being excluded an empty sheet is Maker-first losing. Consequently $k+t≥2u_t+t$. For $t=1,…,8$ the right side is $11,12,11,10,11,12,11,12$. The $t=9$ bound is at least 11, and at $t≥10$ two nonempty components require total at least 12. Already completed targets have a six-stone bounded witness. This excludes unbounded diameter at every earlier deadline and singles out the four-turn allocation at ten. Two separated urgent triples attain it.

## The seven-stone, three-turn search remains local

At charge seven, three Maker turns remain and every live target needs at least three old cells. A nonterminal win must lead to a simultaneous fork of singleton completions under lone-threat defense. There are at most nine Maker stones immediately before that decisive Breaker reply. The two underlying Snakies must therefore intersect in at least one cell. Enumerating all pairs meeting a fixed copy gives 19, 52, 419 and 1,217 possible unions of their two five-cell partial copies at sizes 6, 7, 8 and 9. After deleting two possible future Maker placements, their canonical seed counts are 81, 333, 2,294 and 8,410 at sizes 4 through 7. Add the already completed target as a separate case.

For a seed $K$ let $s=7-|K|≤3$. If $s<3$, every live target contains at least $3-s$ cells of $K$, bounding all effective spare cells by the union of those copies. When $s=3$, take $D$ to be the union of all targets touching $K$. Besides triples inside $D$, include every triple contained in a copy meeting $D$. Indeed any effective cell outside $D$ needs a target containing *all three* spare stones. If every such target is disjoint from $D$, the spare triple lies in a disjoint region and cannot be Maker-first winning in three placements: it needs all three and can present at most one completion on its fifth stone. The disjoint-region theorem shows it is redundant. This gives a finite three-turn enumeration in spite of the unbounded four-turn family.

**FINITE-EXACT census.** The replay enumerates these geometric candidates, tests the occupied residuals against every meaningful first Breaker reply using the three-turn intersection test, and deletes each stone in turn to test inclusion-minimality. The four-, five- and six-stone winners agree individually with the independently generated ninth-deadline three-turn list.

| Old Maker stones | Distinct candidate shapes | Minimal winning shapes |
|---:|---:|---:|
| 4 | 81 | 2 |
| 5 | 3,940 | 28 |
| 6 | 126,578 | 297 |
| 7 | 3,233,984 | 3,614 |

The candidate counts may increase when a larger budget of spare cells is used, even at the same actual number of stones. Only the minimal winning sets are intrinsic. The full run uses one process. For a deterministic partial replay, pass a half-open interval of sorted seed indices, for example `0 10`, and add `emit` to print canonical winning shapes. The union over intervals covering `0…11117` recovers every minimal winner.

```sh
c++ -O3 -std=c++20 05-knowledge/results/nim39_fraction_dynamics_20261210/check_snaky_ten.cpp -o /tmp/math-snaky-ten
/tmp/math-snaky-ten
```

## A finite search for the remaining four-turn cases

Deleting one cell from every three-turn winning core gives 4, 69, 832 and 12,634 distinct seeds of sizes 3, 4, 5 and 6. Fix such a seed $K$ and up to $s=6-|K|$ spare stones. A live target needs two old stones. Put $D$ equal to the union of all targets touching $K$. When all effective spares lie in $D$ the search is already finite.

If some effective spare lies outside $D$, a target supporting it contains a pair of spare stones and no member of $K$. Suppose at least one such spare-supported target intersects $D$. Put its two spare stones in $P$. Both lie in a single copy touching $D$. The possible third spare either lies in $D$ or, if effective, shares a copy with another spare and therefore lies in a copy touching $P$. Enumerating these choices bounds the interacting cases. If every spare-supported target containing an exterior spare avoids $D$, then those targets form a disjoint region unless they can reach an interior spare by another spare-supported target. With at most three spares, such a connection uses two intersecting pairs and its first pair again lies in a copy touching $D$. In the genuinely disjoint case the response theorem discards any region which cannot alter the outcome. A minimal position with two essential regions must be two urgent triples, even when the coarse old-stone graph is connected. Add every connected placement of two disjoint urgent triples explicitly. Fix the orientation of the first, orient the second arbitrarily, and translate it so some old-cell pair has distance at most eight. Every connected placement occurs. This is a reduction to finitely many interacting configurations plus a prescribed family at arbitrary separation.

**FINITE-EXACT four-turn census.** Keeping only positions connected at the distance-eight threshold, the 13,539 seed shapes together with the explicit nearby-triple supplement give exactly **7 four-stone, 152 five-stone, and 13,145 six-stone** inclusion-minimal winners. For a candidate position, the replay obtains every potentially winning first Maker cell from deletions of the three-turn cores. If a core is already contained it allows each live cell. It carries the actual first Breaker cell through the three-turn test and checks all one-stone deletions at the unchanged four-turn budget. The supplement tests 12,540 six-sets, finds 11,366 minimal winners, and adds 5,691 to the old list. The original 7,454 and supplement have 5,675 winners in common. Combining the corrected connected counts with the distant triple-pair theorem gives the full four-turn classification for at most six stones. Passing seed interval `0 0` reproduces the supplement alone.

For an independent full four-turn run, first emit the three-turn list used as its successor index. The optional pair of integer arguments to the second command selects a half-open interval of the 13,539 seed indices; append `emit` to print canonical winning shapes.

```sh
/tmp/math-snaky-ten 0 11118 emit > /tmp/math-snaky-three-turn.txt
/tmp/math-snaky-ten --four /tmp/math-snaky-three-turn.txt
```

In the next layer, four- or five-stone positions with five further Maker turns have **no disconnected minimal winners**. A Maker-first winning region would need at least three starting stones, because its first move must reach a Breaker-first four-turn win and there are no such wins with three stones. Two urgent regions would therefore need at least six stones. For a connected five-stone position, one extra Maker stone cannot create a pair of mutually distant urgent triples: its five old stones are already connected and the added site either joins their component or stays alone. Its optimistic six-stone winning successors are consequently covered by the finite connected catalogue. Given a one-cell deletion of a catalogue core, the at most two additional old stones can be enumerated by adding points at distance at most eight from the growing set in some order, then checking connectivity. This is a finite reduction for the five-turn layer.

### An explicit obstruction set for marked three-turn positions

**PROVED for any finite residual target family.** Suppose Maker has three placements left and Breaker moves next, with a set $B$ of previously occupied Breaker cells. For a prospective first Maker reply $x$, compute its two-turn tactic supports $T_x$ ignoring $B$: residual singleton cells, unions of distinct touching residual pairs, or the empty set for an immediate completed target. A transversal is a set meeting every member of $T_x$. Enumerate its inclusion-minimal transversals of size at most $|B|+2$.

Discard any $x∈B$. If some transversal $J$ has $|J\setminus B|≤1$, then $x$ is already defeated even after an ineffective first Breaker move. Otherwise exactly the following first Breaker cells spoil this response:
$$
             \{x\}\;\cup\!\bigcup_{J:\;|J\setminus B|=2}(J\setminus B).
$$
A win requires the intersection of these obstruction sets over the retained responses to be empty. If no response remains, Maker loses. A target already completed at the beginning wins immediately.

Indeed, choosing $b$ as the next Breaker cell, an additional final blocker $c$ kills all of the response's tactics precisely when $B∪\{b,c\}$ contains a transversal. Its size is at most $|B|+2$, so every relevant transversal contains a minimal one in the enumerated size range. If two points of a minimal transversal remain uncovered, $b$ must take one and $c$ can take the other. If fewer remain, $c$ alone suffices. A direct completion has an empty support and admits no transversal. Minimal transversals can be generated by choosing any still-unhit tactic and branching on its at most three cells. This permits the same physical seven-stone geometry to be reused under different earlier Breaker marks.

## A removable singleton with six placements left

**PROVED.** Let one old Maker stone be at Chebyshev distance greater than 16 from every other old Maker stone. At a horizon of six further Maker placements, removing the isolated stone preserves the outcome with either side to move and with any prior Breaker stones held fixed.

After the next Maker placement $x$, five turns remain. If $x$ lies within eight of the isolated stone, it cannot lie within eight of a stone in the main group. Its component then has at most two Maker stones; this component is Maker-first losing at five turns because a first move can reach at most three stones, and no three-stone set is Breaker-first winning in four turns. Without the initial singleton, the component containing $x$ is also losing. If $x$ goes elsewhere, the singleton remains in a separate losing component. In every case the five-turn union rule gives the same outcome. After deleting the stone, using $x$ at its former site is also ineffective; in the original game this has the same consequence as playing a fresh distant cell. The proof applies after any choice of an initial Breaker reply. If deleting the Maker stone makes a formerly occupied site available as that reply, the new block there is ineffective and can be simulated by a distant block, since the region is still Maker-first losing.

Consequently, in the four-stone/six-turn layer, a deletion seed of size three from a five-turn winning core need only be augmented within distance 16 of the seed. A completely new Snaky can in principle fit in six turns. Thus the simple old-stone incidence argument used at five turns would have been insufficient here.

## From the finite late catalogues back to the opening

The remaining lower-charge layers admit much smaller candidate domains than the [general finite torus](FINITE-BOARD.md). This is a reduction; it does not give the uncomputed outcomes.

* **Four stones, six turns.** Each minimal five-turn core has size four or five (three old stones cannot win in five more turns, by the eight-deadline proof). A size-four deletion gives the entire candidate. A size-three deletion can be augmented by one stone within distance 16, by the singleton lemma. If the current set already contains a five-turn core, unrestricted later-carry evaluation needs to consider new cells within eight of the current set together with one distant pass: at the next five-turn position that new isolated cell is Maker-first losing.
* **Three stones, seven turns.** Take the direct size-three deletions of the four-stone/six-turn cores. The only smaller winning successor is the straight three-stone core, already classified at the nine deadline. Take both of its two-stone deletions $K$ and allow one spare $z$ within distance 18 of $K$. For any remaining position $K∪\{z\}$ with greater separation which is not a direct deletion of a four-stone core, every possibly winning reply must finish the straight triple on $K$: $z$ is too far to form a triple with the other stones. The new cell is within two of $K$, so $z$ still lies more than 16 from that triple and is redundant with all earlier blocks retained. For a marked current set that already contains the straight core, the finite choices are sites within distance 16 of the current set and a distant pass, again by the singleton lemma for the next six-turn position.
* **Two stones, eight turns.** The nine-deadline proof excludes two-stone wins in seven turns, even against a fresh Breaker. A winning next position must therefore use all three stones of a three-stone core, leaving just its direct pair deletions. The one-stone opening is handled by direct extension once this pair layer is known.

When a possible distant pass is needed, choose its representative after the first Breaker reply, outside the finite old and blocked neighborhoods. No single preliminary block can take away that option. At the next layer its singleton has score zero and may be removed, so the representative does not condition the strategy on an absolute coordinate. On all other branches carry actual earlier Breaker stones. The combination of this opening reduction and the disjoint triple-pair theorem retains genuinely independent attacks while giving finite choices for every step at the ten-move deadline.

The five-turn search takes the full connected four-turn catalogue as its second input. Its corrected seed range has 21,557 entries: 11 triples, 261 four-sets and 21,285 five-sets. To reproduce any one shard, put its half-open endpoints after the two input paths. Omitting the endpoints runs the whole layer. The optional final argument `emit` prints canonical winners. Each output shape is self-contained, so completed shards can be unioned after an interruption.

**FINITE-EXACT corrected five-turn census.** With at most five old Maker stones, Breaker to move and five Maker turns remaining, the entire plane has exactly **28 four-stone and 687 five-stone** inclusion-minimal winning shapes up to lattice symmetries. The original restricted search found these 715 shapes. An additional four-turn option must create a newly added six-stone core. With at most five old stones any affected current position is therefore an exact five-stone deletion of that core. On the corrected predecessor list the replay tests every connected five-stone deletion of every six-stone core: 19,546 candidates and 571 minimal winners, all already present in the original 715. Four-stone positions cannot acquire an option reaching a six-stone set. No old minimum can cease to be minimal. A separate fresh replay over all 21,557 corrected seed indices produces exactly the same 715 shapes, individually. The four-stone list agrees shape by shape with the independent ninth-deadline solver, as do all 159 four-turn shapes on at most five stones and all 327 three-turn shapes on at most six stones.

**PROVED with the corrected finite catalogue.** The four- and five-stone cores have maximum Chebyshev diameter three and six, respectively. This sharpens the radius 16 above to **11** when there are only four starting stones. Write the position as three main stones plus a singleton at distance greater than 11 from each. Even if the first Breaker block is ignored, any successful next Maker cell must establish one of the five-turn cores. A core containing the singleton must also contain at least two main stones, contradicting its diameter bound. Thus the only possible reply completes a four-stone core on the main triple and lies within three of every main stone. The singleton still has distance greater than eight and contributes zero in the five-turn region sum, with all earlier blocks carried. A move or block at the newly vacated singleton can be represented by a distant pass. This gives the same outcome after deletion, for either player to move. In the next layer the candidate augmentation radius 18 consequently drops to **13**, and the marked straight triple needs only a radius-11 neighborhood and a pass. The more general radius-16 statement above applies without the four-stone restriction.

The opening replay uses the exact version of the same neighborhood test. Let $N$ be the union of all Snaky placements through the origin. It has 41 cells; $N-N$ has 173. At five turns two old sites' complete target neighborhoods intersect precisely when their difference belongs to $N-N$. For a singleton $z$ farther than six from the other three cells $K$, all potentially successful next moves $x$ must form a five-turn four-core on $K$. If $(K\cup\{x\})\cap(z+N-N)$ is empty for each such $x$, removing $z$ preserves the result with all earlier marks. This is a finite shape-dependent sharpening of the radius-11 test.

```sh
/tmp/math-snaky-ten --four /tmp/math-snaky-three-turn.txt 0 13539 emit > /tmp/math-snaky-four-turn.txt
/tmp/math-snaky-ten --five /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt 0 1 emit
```

**FINITE-EXACT six-turn census.** The corrected five-turn input has 820 deletion seeds, 21 triples and 799 four-sets. Exhausting those seeds with the singleton reduction gives exactly the straight three-stone core and **159 four-stone** minimal winners. Their maximum Chebyshev diameter is five. The corrected seven-turn deletion frontier has 72 seeds, two pairs and 70 triples. The opening replay carries the earlier marks, represents an ineffective distant Maker move by an unblockable pass, and restricts marks only to the union of surviving future continuations. For a deterministic six-turn replay, emit the complete five-turn list and pass a half-open seed interval. The upper endpoint `-1` selects the entire remaining range.

```sh
/tmp/math-snaky-ten --five /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt 0 21557 emit > /tmp/math-snaky-five-turn.txt
/tmp/math-snaky-ten --opening 6 /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt /tmp/math-snaky-five-turn.txt 0 -1 > /tmp/math-snaky-six-turn.txt
```

The opening implementation packs a row and column at stride 128. Initial six- and seven-turn candidate spans are at most 19 and 20. At eight or nine turns the first completed three-stone successor uses all old stones and has span at most 20, including the starting coordinate. Subsequent extension bounds at seven, six, five and four turns are respectively 11, 8, 8 and 8. The first two are the singleton reductions; at five turns a newly used cell in a connected four-turn core has an adjacent old cell at the distance-eight threshold, and the three-turn catalogue has diameter at most eight. If a smaller core is already present, its live target cells at these late steps lie within four of an old cell. Final residuals extend at most four more. Thus the column span of each continuation through the three-turn test is at most $20+11+8+8+8+4=59$, below the signed half-stride 64. Each carried block is retained only if it belongs to a continuation of the current node.

**FINITE-EXACT seven-turn census.** Checking all 72 corrected deletion seeds gives exactly six inclusion-minimal winners with at most three old stones, all triples. With coordinates in row, column order the six representatives are

```text
(0,0) (0,1) (0,2)       (0,0) (0,1) (1,0)       (0,0) (0,1) (1,2)
(0,0) (0,1) (2,0)       (0,0) (0,1) (2,2)       (0,0) (1,2) (2,1)
```

The two seed pairs generate respectively 360 and 379 candidate triples before merging; the other 70 seeds are direct triple deletions. A pair of old stones permits a **Maker-first** eight-move win exactly when its displacement, up to square symmetry, is $(0,1),(0,2),(1,1),(1,2)$ or $(2,2)$, because one placement must reach a three-stone core. Only the first two axial pairs could already extend to the straight six-turn core at seven moves. The five displacements are the entire domain that must still be tested with Breaker to move first.

```sh
/tmp/math-snaky-ten --opening 7 /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt /tmp/math-snaky-five-turn.txt /tmp/math-snaky-six-turn.txt 0 -1 > /tmp/math-snaky-seven-turn.txt
```

## Five physical defenses close the ten-move opening

**PROVED by finite exhaustion.** With two initial Maker stones, Breaker to move, eight remaining Maker placements, and no previous Breaker stones, no pair is Maker winning. Fix one stone at the origin. The following representatives use row, column coordinates. The last two columns count third Maker placements reaching one of the six seven-turn cores, before and after excluding the displayed Breaker stone.

| Second stone | First Breaker stone | Geometric replies | Unoccupied replies |
|---|---|---:|---:|
| $(0,1)$ | $(0,-1)$ | 18 | 17 |
| $(0,2)$ | $(0,1)$ | 5 | 4 |
| $(1,1)$ | $(1,0)$ | 8 | 7 |
| $(1,2)$ | $(0,1)$ | 8 | 7 |
| $(2,2)$ | $(0,1)$ | 4 | 3 |

For any pair outside the table, the third Maker stone cannot reach an unmarked seven-turn winner, even if Breaker passes. For each listed pair, the ordinary marked-game recursion finds the displayed first block. Each of the 38 remaining geometric replies then gives Breaker a defense for seven further Maker placements with the displayed mark already occupied. Every other Maker reply loses even if that mark is discarded. The row–column isometry used to orient the pair is also applied to its defender. In an ordinary play from empty, Breaker can therefore make any legal reply to Maker’s first placement. If that earlier reply happens to occupy the displayed defending cell, Breaker uses an arbitrary free cell on the second turn and retains the existing defender. Adding Breaker stones preserves a defense. Thus any finite guaranteed completion on the ordinary plane would take at least eleven Maker moves.

**CITED upper bound.** Alex Lipkinz’s strategy forces a copy on the infinite square board by Maker move 17. The verifier checked the plane theorem at source commit `71da1e95`. With the lower bound above, the optimal deadline $H$ for an empty board satisfies $11\le H\le17$. The earlier 19-move certificate and the geometric count of 19 forks measure different quantities. [Verification report](https://github.com/bigospeedrun/verifier/issues/329) · [Strategy records](https://bigospeedrun.com/other/snaky)

There is a single geometric rule for the second Breaker placement. Let the first Maker stone be $a$ and the second be $a+d$. If $d$ is a unit axial step, choose $a-d$. In every other case, step one unit from $a$ toward $a+d$ along a coordinate of largest absolute displacement, breaking ties either way. For $(1,1)$ and $(2,2)$ the two tie choices are related by the reflection fixing both Maker stones. The five rows give exactly this rule up to square symmetry, and all other displacements permit any free reply. If the selected neighbor is already Breaker's, choose another free neighbor of $a$. Thus Breaker can spend both opening replies among the four axial neighbors of the very first Maker stone.

The full discovery replay searches for a block at each pair. A separate verification option accepts the supplied block, tests every remaining geometric reply and bypasses the opening’s search for a good first move. This path uses the coordinate version of the four-turn transversal tests and direct residual tactics at marked three-turn nodes; the optimized discovery pass also supports one-word transversal masks. All five direct verification runs completed, covering the 38 displayed continuations and 59,944,035 marked three-turn node evaluations across those runs. With the three- through seven-turn catalogue files obtained above, the following commands reproduce discovery and verification.

```sh
set -- /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt /tmp/math-snaky-five-turn.txt /tmp/math-snaky-six-turn.txt /tmp/math-snaky-seven-turn.txt
/tmp/math-snaky-ten --opening 8 "$@" 0 -1 defenses
/tmp/math-snaky-ten --opening 8 "$@" 0 1 verify 0 -1
/tmp/math-snaky-ten --opening 8 "$@" 1 2 verify 0 1
/tmp/math-snaky-ten --opening 8 "$@" 2 3 verify 1 0
/tmp/math-snaky-ten --opening 8 "$@" 3 4 verify 0 1
/tmp/math-snaky-ten --opening 8 "$@" 4 5 verify 0 1
```

## A line side test: four more placements

**PROVED.** Give Maker every lattice point of any oblique straight line in advance, let Maker move first, and allow four more placements. Breaker prevents Snaky. This holds for infinitely many original stones and every real line distinct from a horizontal or vertical line. An oblique line intersects each of Snaky's two parallel rows or columns at most once. Thus a completing copy must contain two old line points and all four new stones. Its two old points force its line direction, up to square symmetry, to be $(m,1)$ with $m=1,2,3,4$. Lines containing fewer than two lattice points are already excluded by the same condition.

Center Maker's first new stone at $(0,0)$. Write the line as $x-my=c$ and use central reflection to take $c>0$. Only copies through the origin with two points at height $c$ remain live. Each leaves a residual triple, and Breaker now moves first with three Maker placements remaining. The table gives all possible positive heights, followed in the same order by their numbers of residual triples. In all eleven cases the exact three-turn tactic test is losing. This enumeration uses only the 48 target placements through one cell and the three-turn rule.

| $m$ | Heights $c$ | Residual triples |
|---:|---|---|
| 1 | 1, 2, 3 | 10, 4, 2 |
| 2 | 1, 2 | 6, 2 |
| 3 | 1, 2, 3 | 5, 2, 1 |
| 4 | 1, 2, 3 | 2, 1, 1 |

For comparison, the full horizontal line permits a Maker-first win in exactly two placements. After placing one stone in the adjacent row, either neighboring stone in that row completes a Snaky, since the entire four-cell base can be chosen on the old line. Two new stones are necessary. A horizontal line also has a finite four-turn boundary. With Breaker next, its only minimal four- and five-stone sets are $0123$ and $02346$, writing columns as digits. Among six stones connected at distance eight there are 43 minimal winners. Direct enumeration of all 16,640 connected six-stone line shapes up to reflection agrees individually with the geometric solver; use `--line-four THREE-CATALOGUE FOUR-CATALOGUE` for this independent check. The urgent triples $012$, $013$, $023$ cease to be Maker-first winning after one preliminary block exactly at columns $\{-1,3\}$, $\{-1,2,4\}$, $\{-1,1,4\}$ respectively. Physical translations add the same offset to the block set. Thus two triples with disjoint such block sets guarantee a win, subject to testing smaller subsets for minimality. Every more distant minimal winner satisfies this criterion by the region theorem.

Precisely six minimal configurations evade this two-triple certificate, up to translation and reflection. They are $012456$, $012457$, $012467$, $013568$, $013578$ and $023568$. For $012456$, the shared blocker at column 3 can stop either isolated triple. Against the full set, the marked three-turn test gives exactly two winning Maker replies to that block, at columns $-1$ and $7$. These mixed attacks show why knowing the two original threats' individual block sets does not classify all nearby placements. [Eleven oblique cases, corrected horizontal catalogue and first reply test](check_snaky_lines.py)

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_snaky_lines.py /tmp/math-snaky-four-turn.txt
```

### The fifth placement selects the diagonal

**PROVED by a finite native-game reduction.** If Maker receives every lattice point of a straight line and moves first, a lattice row or column wins in exactly two further placements. A lattice diagonal of slope $1$ or $-1$ wins in exactly five. Every other line is defended through five. Among oblique lines the only winning first placement lies at determinant height one from such a diagonal, up to reflection and translation along the diagonal. An **arbitrary finite or infinite initial Maker set contained in an oblique line** can win in five further placements precisely when it contains four consecutive points of a lattice diagonal. Four points $(0,0),(1,1),(2,2),(3,3)$ suffice: play $(2,1)$, reaching a five-stone, four-turn core independently present in the ninth-deadline catalogue.

A line with at most one lattice point loses at five: with only five Maker stones before the final placement, two distinct simultaneous completions would require two target copies sharing five cells, whereas distinct copies share at most four. Otherwise write its primitive direction, up to square symmetry, as $(a,b)$ with $1\le b\le a$ and $\gcd(a,b)=1$. If $a>8$, the old points lie in disjoint target regions. Each single-point region loses even with Maker first, so Breaker can answer in the region just played. The same local-response proof works with infinitely many regions since the deadline is finite.

For $a\le8$ normalize Maker's first stone to the origin. It must lie in a copy touching the line: any target reachable in five turns uses an old point, and if no such copy uses the first stone the four-turn obstruction applies. Write the line as $bx-ay=c$ and reflect to make $c>0$. Only 22 primitive directions and 373 direction/height pairs arise from the copies through the origin. Fix one. After the next Maker stone $z$, every live three-turn target must contain either $0$ or $z$, since the entire old line supplies at most two points to a copy. If $\|z\|_\infty\le8$, list all those copies, remove the old line and the two new cells, then apply the three-turn test with Breaker's actual intervening mark retained.

For $\|z\|_\infty>8$ the two target supports are disjoint. A single support with one off-line point is Breaker-first losing in three by the four-turn line result. Hence a remote second placement wins precisely if *both* supports are Maker-first winning in three. An intervening Breaker mark that destroys the first support's urgency defeats every remote reply. If that support remains urgent, a translation arbitrarily far along the original line reproduces it beyond all existing stones and marks. These alternatives give its exact set of defeating preliminary blocks. Intersect it with the defeating blocks for every winning nearby $z$, which consist only of $z$ and cells in its finite residuals. This keeps the order of the two decisions: Breaker first commits to a physical block, then Maker may choose a remote translation.

The replay evaluates the 373 classes and retains only $(a,b,c)=(1,1,1)$. For arbitrary subsets, a first move made on the original line still leaves the position dominated by the full line with four more placements, which loses. Any winning first move off the line is still winning on enlarging the old set to the entire line, so normalize it to $0$ with $x-y=1$. The required four cells are $(n,n-1)$ for $n=-1,0,1,2$. Omit just one of them from the otherwise full line. If $n=-1$ or $0$, Breaker takes $(1,1)$; if $n=1$ or $2$, Breaker takes $(-1,-1)$. The replay directly checks that this mark removes the first region's three-turn urgency and that no legal second placement within radius eight wins the marked three-turn game. In particular the hole itself is a legal Maker reply and is tested. More distant second moves lose by the disjoint-region rule, since any single translated region remains dominated by the full oblique line with that additional stone. Every starting subset missing the same point is dominated by this one-hole loss. This proves the stated necessity regardless of cardinality or spacing. The separate deletion check against all four-turn cores of size at most six recovers the same four-point segment. Equivalently a run from $(j,j)$ to $(j+3,j+3)$ permits exactly the two first cells $(j+1,j+2)$ and $(j+2,j+1)$ for that run. [Replay of both line deadlines](check_snaky_lines.py)

### An exact rule for the first Breaker block on a diagonal

**PROVED.** On the diagonal $(j,j)$ let $S=\{i:(i+k,i+k)\text{ is initially Maker's for }0\le k\le3\}$. With five Maker placements remaining and no earlier blocks, Maker-first wins exactly when $S$ is nonempty. Breaker-first wins for Maker exactly when two members of $S$ differ by at least three. Thus the inclusion-minimal diagonal sets for a Breaker-first win are seven consecutive stones, or two four-stone runs separated by at least one vacant diagonal cell. The latter can have arbitrarily large separation.

Fix the permitted Maker opening at the origin and $x-y=1$. Compute which *preliminary* blocks defeat that particular opening, first with only its four required diagonal stones and then with the entire diagonal. In both cases the same ten Cartesian cells defeat it, including the opening itself:

```text
(-1,-3)  (0,-2)  (-1,-1)  (1,-1)  (-1,0)
( 0, 0)  (2, 0)  ( 0, 1)  (1, 1)  ( 3,1)
```

For the calculation, take every nearby second move whose fresh three-turn residual wins. A relevant preliminary mark must belong to a residual, forbid one of these moves or forbid the initial opening. On the full line include the first region's three-turn support for the remote option as above. For every remaining preliminary mark, retain it while intersecting the possible *next* Breaker blocks. The bare four-point segment has no usable distant second region. On the full line a second urgent region, when needed, can be translated past both marks. The four-point and full-line profiles coincide; none of their ten cells is an old diagonal site. Monotonicity therefore gives exactly the same ten blockers for the fixed opening on any intermediate old set. A preliminary block at a vacant diagonal site also fails by the bare-segment test.

A four-run on $(0,0),\ldots,(3,3)$ permits the two first cells $(1,2)$ and $(2,1)$. Translating the displayed mask to $(1,2)$ and intersecting it with its reflection across the diagonal leaves the six cells $(k,k+1)$ and $(k+1,k)$ for $k=0,1,2$. These are the two off-diagonal corners adjacent to each of the run's three links. A single Breaker cell defends the whole board exactly if it belongs to this six-cell set for every four-run, by the first-move classification. For nonempty $S$ of spread $d\le2$ there are exactly $2(3-d)$ such cells; if $S$ contains starts at distance at least three, there are none. Two runs differing by three overlap in one point, giving seven consecutive stones. Runs differing by four already contain such a seven-set, while runs differing by five or more give two disjoint four-runs with a gap and no redundant stones. [Marked diagonal replay](check_snaky_lines.py)

With at most four oblique old stones, a sixth Maker placement adds exactly one shape up to symmetry and translation. Besides four consecutive diagonal cells, the indices $0,1,3,4$ on a lattice diagonal win: play $(3,1)$ or $(1,3)$ when the old cells are $(j,j)$ at those indices. The hole theorem rules out a win in five. For six placements the first move must form a four- or five-stone five-turn core; no such core lies entirely on an oblique line. Deleting a single cell from the corrected five-turn catalogue leaves precisely those two collinear patterns on oblique lines. Passing the five-turn catalogue as a second path to the [line replay](check_snaky_lines.py) checks the deletion census.

### Nineteen urgent diagonal words and 56 defended words

Represent an initial subset of $n$ consecutive lattice-diagonal sites by its binary word. All later moves still use the entire infinite plane. At the five-placement deadline, score 0 consists of words avoiding $1111$. Score 1 consists of words with exactly one maximal ones-run of length 4, 5 or 6 and all other runs of length at most 3. A word scores 2 precisely if it has a run of seven, or two separate runs of at least four. The exact numbers are

| Diagonal sites | Score 0 | Score 1 | Score 2 |
|---:|---:|---:|---:|
| 6 | 56 | 8 | 0 |
| 7 | 108 | 19 | 1 |
| 8 | 208 | 45 | 3 |

For the generating functions including the empty word, put $D=1-x-x^2-x^3-x^4$. The score-zero function is $A=(1+x+x^2+x^3)/D$, by separating an initial short ones-run with a zero. On either side of the unique long run of a score-one word is an empty context or a short-run word separated by one zero. Each context has series $1+xA=1/D$. Thus the score-one function is $(x^4+x^5+x^6)/D^2$ and the score-two function is $1/(1-2x)-A-(x^4+x^5+x^6)/D^2$. The eight-site row applies directly to the occupancy bits on one diagonal of an $8\times8$ binary matrix used as the initial position. The nineteen urgent seven-bit masks have a run-based definition; the nineteen six-stone one-turn forks have a target-overlap definition. There is a direct obstruction to identifying them by containment: on each of the nineteen forks, the maximum number of occupied points on any lattice diagonal is exactly two. Each urgent diagonal mask contains four consecutive diagonal points. Thus no translation or square symmetry embeds even one of the full urgent masks into a six-stone fork.

At seven further placements and with at most **three** oblique old stones, the corrected six-turn cores admit exactly three collinear deletion patterns. On a lattice diagonal they have indices $012$ or $013$ up to reversal. The new direction is a **knight move**: take three consecutive points along primitive vector $(1,2)$ or its square symmetries. For $(0,0),(1,2),(2,4)$ the six winning first cells are $(0,1),(0,2),(1,1),(1,3),(2,2),(2,3)$. No pair on an oblique line can complete the smaller straight six-turn core in one move. Combined with the five-turn-catalogue deletion result, all three configurations first win at seven further placements. The optional third catalogue path checks these patterns.

### The reflection quotient gives 61 defended positions

Mark the two endpoints of the $n$-site observation window and let its reversal act on the binary mask. Translation of a pattern *inside* the marked window can give a different word. Write $A_n=[x^n]A$ for the number of defended words and $P_n$ for the number fixed by reversal. For $m\ge2$,
$$
 P_{2m}=A_{m-1}+A_{m-2},\qquad P_{2m+1}=A_m+A_{m-1}+A_{m-2}.
$$
An even palindrome doubles the terminal ones-run of its left half, so this run must have length zero or one. For an odd palindrome, a central zero admits any avoiding left half; a central one permits terminal run zero or one. Burnside gives $(A_n+P_n)/2$ defended masks modulo reversal. All mask orbits, without reference to the outcome, number $(2^n+2^{\lceil n/2\rceil})/2$.

| Window | All mask orbits | Defended words | Defended palindromes | Defended orbits | Urgent orbits | Breaker-first winning orbits |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 | 2 | 0 | 0 |
| 2 | 3 | 4 | 2 | 3 | 0 | 0 |
| 3 | 6 | 8 | 4 | 6 | 0 | 0 |
| 4 | 10 | 15 | 3 | 9 | 1 | 0 |
| 5 | 20 | 29 | 7 | **18** | 2 | 0 |
| 6 | **36** | **56** | 6 | 31 | **5** | 0 |
| 7 | 72 | 108 | 14 | **61** | 10 | **1** |
| 8 | 136 | 208 | **12** | 110 | 24 | 2 |

At seven sites only two of the 16 palindromes contain a four-run. They are the urgent $0111110$ and the Breaker-first winning $1111111$. This gives $61=(108+14)/2$ for the defended reversal quotient, while the oriented urgent column has 19 words. The entries give native meanings to $2,3,6,18,36$ and $1,2,3,5,6,12,56,61$ using the stated window, outcome and symmetry. The counting functions also produce other values. A correspondence with an external prime or divisor selection would require additional structure. [Word and reversal replay](check_snaky_lines.py)

### Extending an odd cycle along the diagonal

A periodic binary word gives an actual infinite-board Snaky position by putting stones at $(j,j)$ according to the bit at $j\bmod p$. Every four-run now repeats at arbitrarily many separated starts. Thus the only scores are 0 and 2: the periodic word is defended through five exactly when it avoids $1111$ cyclically. A change of period origin translates the lattice; a reversal reflects it. These symmetries allow necklaces and bracelets to count the position up to the corresponding actions.

Let $T$ have states $0,1,2,3$ recording the current trailing ones-run, one zero-labelled arrow from every state to 0, and a one-labelled arrow $j\to j+1$ for $j<3$. Every admissible cyclic word contains a zero and specifies a unique closed walk with a marked origin. Thus $L_p=\operatorname{tr}(T^p)$ counts its defended labelled words. The trace satisfies the same fourth-order recurrence, starting $L_0=4,L_1=1,L_2=3,L_3=7$. For odd prime $p$, a nonidentity rotation fixes only the constant zero among defended words, giving $(L_p+p-1)/p$ defended necklaces.

For $p=2m+1$ each reflection fixes words of the form $b\,u\,u^{\mathrm{rev}}$, with $|u|=m$. At the opposite edge, the final ones-run of $u$ must have length at most one. At the fixed vertex, $b=0$ imposes no further constraint, while $b=1$ also requires an initial ones-run of length at most one. For $m\ge4$ the number fixed is $F_p=A_{m-1}+A_{m-2}+A_{m-2}+2A_{m-3}+A_{m-4}$, by pinning the required zero or zero-and-one at each constrained end. Burnside gives $(L_p+p-1+pF_p)/(2p)$ defended bracelets. At **period 19** the counts are $L_{19}=260111$, $F_{19}=565$, **13691** defended necklaces and **7128** defended bracelets. The replay independently obtains $L_p$ by rooting the word at one of its $k$ zeros and summing $\frac pk [z^{p-k}](1+z+z^2+z^3)^k$. The cyclic predicate applies to every period; its construction does not single out Fermat primes. [Cyclic run calculation](check_snaky_lines.py)

### A one-bit Nim edit decomposes the nineteen as $12+5+2$

View an occupancy mask as a binary Nim word; toggling bit $i$ is XOR with $2^i$. Write $J_n$ for the number of edges of the $n$-dimensional Boolean cube with score 0 at one end and score 2 at the other. A score-zero word has every ones-run of length at most three. Inserting one stone can only merge the two adjacent runs. To reach score 2 the new run must have length seven, so the edited substring must be $1110111$ with the middle zero toggled. The outer contexts must be empty or separated by a zero. Conversely each such marked hole gives a jump, hence $J(x)=x^7/D^2$.

Given any urgent word, replace its unique long run of length $\ell=4,5,6$ by $1110111$, marking the middle toggle. This is a bijection preserving the two outer contexts. If $U_n$ counts urgent $n$-bit words, it gives $U_n=J_{n+1}+J_{n+2}+J_{n+3}$. In particular the 19 urgent seven-bit words split as **12** with a four-run, **5** with a five-run, and **2** with a six-run. This is a decomposition by an actual game predicate and a reversible one-bit move.

On the eight-site diagonal exactly **18** cube edges join score 1 to score 2. Each of the three winning words (a seven-run at either end, or the eight-run) has exactly six urgent one-cell deletions. A seven-run also has one score-zero deletion at its center; the eight-run has two endpoint deletions retaining score 2. This accounts for the two score-zero-to-two edit edges $J_8=2$ as well. [Single-bit edge replay](check_snaky_lines.py)

### Sparse random diagonal masks have a three-valued Poisson limit

**PROVED.** On a marked length-$n$ window, occupy cells independently with probability $p_n$ and suppose $np_n^4\to\lambda\in[0,\infty)$. The probabilities of scores $0,1,2$ converge respectively to
$$
 e^{-\lambda},\qquad \lambda e^{-\lambda},\qquad 1-(1+\lambda)e^{-\lambda}.
$$
The same limit holds for a uniformly chosen set of exactly $m$ occupied sites when $m^4/n^3\to\lambda$. If the sampled word is instead extended periodically along the infinite diagonal, the limiting vector becomes $(e^{-\lambda},0,1-e^{-\lambda})$. Under this coupling the probability of changing the Breaker-first outcome tends to $\lambda e^{-\lambda}$.

Let $X$ count starts of four consecutive ones. For fixed $r$ the ordered $r$-tuples of disjoint four-windows contribute $(n^r+O_r(n^{r-1}))p_n^{4r}$ to $\mathbb E(X)_r$. Group overlapping windows into $c<r$ connected components. There are $O_r(n^c)$ placements, and their union contains at least $4c+(r-c)$ positions, since distinct starts in one component each add at least one position to its interval. Their contribution is $O_r((np_n^4)^c p_n^{r-c})$, tending to zero. The factorial moments give $X\Rightarrow\mathrm{Poisson}(\lambda)$. At fixed charge a prescribed set of $j$ positions is occupied with probability $(m)_j/(n)_j$, asymptotic to $(m/n)^j$ for fixed $j$ when $\lambda>0$. The same computation applies; at $\lambda=0$ the first moment suffices in either model.

Two starts at distance one or two occur with probability $O(np_n^5)$, or $O(n(m/n)^5)$ at fixed charge. Off this event the three-valued score is $\min(2,X)$. A four-run crossing the seam has probability $O(p_n^4)$ or $O((m/n)^4)$. Periodic extension repeats every surviving start arbitrarily far away, so its score is twice the indicator of any cyclic hit. This separates the effect of replicating a single rare occurrence from the vanishing contribution of seam-crossing runs.
