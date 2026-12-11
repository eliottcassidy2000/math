# At the tenth Snaky deadline, distant threats can both be essential

**CORRECTION — connected six-stone census, 2026-12-11.** The four-turn generator missed the horizontal six-set $\{0,1,2,10,11,12\}$. The graph joining stones at distance at most eight is connected, yet the two triples have disjoint tactic supports. Each can extend to a winning four-set if Breaker opens at the other end. Every proper subset loses. The count 7,454 is **REFUTED**. Adding all nearby urgent-triple pairs gives 13,145 six-stone winners, with 5,691 newly recovered. The dependent five-turn census of 687 five-sets, its deletion-seed counts, the diameter-based radii 11 and 13, and early layers run from those catalogues are **WITHDRAWN** pending a corrected replay. The older five-turn 28 four-sets have independent support from the ninth-deadline proof. The disjoint-region theorem, first unbounded-diameter deadline, three-turn census, four-turn lists through five stones and general radius-16 reduction retain their proofs. The eighth- and ninth-deadline lower bounds were obtained independently. The replay now explicitly enumerates all in-range unions of two urgent triples, including cases whose old-stone graph is connected.

**PROVED.** Give Maker at most six initial stones, with Breaker to move and four Maker turns remaining, on the ordinary infinite Snaky board. Suppose the old stones fall into at least two components when cells of Chebyshev distance at most eight are joined. Every inclusion-minimal winning position of this kind is exactly **two separated triples**, each congruent to one of the four triples below. Every such pair wins. In particular two horizontal consecutive triples can be separated by an arbitrarily large distance and still form a minimal six-stone win. The result describes gifted positions at total deadline ten; the opening game has already been bounded through [move nine](SNAKY-NINE.md).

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
* **Three stones, seven turns.** Take the direct size-three deletions of the as-yet-to-be-classified four-stone/six-turn cores. The only smaller winning successor is the straight three-stone core, already classified at the nine deadline. Take both of its two-stone deletions $K$ and allow one spare $z$ within distance 18 of $K$. For any remaining position $K∪\{z\}$ with greater separation which is not a direct deletion of a four-stone core, every possibly winning reply must finish the straight triple on $K$: $z$ is too far to form a triple with the other stones. The new cell is within two of $K$, so $z$ still lies more than 16 from that triple and is redundant with all earlier blocks retained. For a marked current set that already contains the straight core, the finite choices are sites within distance 16 of the current set and a distant pass, again by the singleton lemma for the next six-turn position.
* **Two stones, eight turns.** The nine-deadline proof excludes two-stone wins in seven turns, even against a fresh Breaker. A winning next position must therefore use all three stones of a three-stone core, leaving just its direct pair deletions. The one-stone opening is handled by direct extension once this pair layer is known.

When a possible distant pass is needed, choose its representative after the first Breaker reply, outside the finite old and blocked neighborhoods. No single preliminary block can take away that option. At the next layer its singleton has score zero and may be removed, so the representative does not condition the strategy on an absolute coordinate. On all other branches carry actual earlier Breaker stones. The combination of this opening reduction and the disjoint triple-pair theorem retains genuinely independent attacks while giving finite choices for every step at the ten-move deadline.

The five-turn search takes the full connected four-turn catalogue as its second input. Its corrected seed range has 21,557 entries: 11 triples, 261 four-sets and 21,285 five-sets. To reproduce any one shard, put its half-open endpoints after the two input paths. Omitting the endpoints runs the whole layer. The optional final argument `emit` prints canonical winners. Each output shape is self-contained, so completed shards can be unioned after an interruption.

**WITHDRAWN five-turn census from the incomplete predecessor list.** With at most five old Maker stones, Breaker to move and five Maker turns remaining, the entire plane has exactly **28 four-stone and 687 five-stone** inclusion-minimal winning shapes up to lattice symmetries. The union of all 13,748 seed indices gives these 715 shapes. The four-stone list agrees shape by shape with the independent ninth-deadline solver, as do all 159 four-turn shapes on at most five stones and all 327 three-turn shapes on at most six stones.

**CONDITIONAL on the five-turn diameter bounds after the catalogue correction.** The four- and five-stone cores have maximum Chebyshev diameter three and six, respectively. This sharpens the radius 16 above to **11** when there are only four starting stones. Write the position as three main stones plus a singleton at distance greater than 11 from each. Even if the first Breaker block is ignored, any successful next Maker cell must establish one of the five-turn cores. A core containing the singleton must also contain at least two main stones, contradicting its diameter bound. Thus the only possible reply completes a four-stone core on the main triple and lies within three of every main stone. The singleton still has distance greater than eight and contributes zero in the five-turn region sum, with all earlier blocks carried. A move or block at the newly vacated singleton can be represented by a distant pass. This gives the same outcome after deletion, for either player to move. In the next layer the candidate augmentation radius 18 consequently drops to **13**, and the marked straight triple needs only a radius-11 neighborhood and a pass. The more general radius-16 statement above applies without the four-stone restriction.

```sh
/tmp/math-snaky-ten --four /tmp/math-snaky-three-turn.txt 0 13539 emit > /tmp/math-snaky-four-turn.txt
/tmp/math-snaky-ten --five /tmp/math-snaky-three-turn.txt /tmp/math-snaky-four-turn.txt 0 1 emit
```
