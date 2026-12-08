# Snaky on a transitive frame: word order, then adversarial continuation

Sources: the [Big O Speedrun race and verifier](https://bigospeedrun.com/other/snaky), [OpenAI's 21-move packet](https://github.com/openai/math/tree/main/preprints/Snaky-in-21-Maker-moves-September-25-2026), the archive's [October Snaky comparison](../seven_twentyone_mersenne_openai_math_20261006.md), [reflexive determinants and transitive routing](../reflexive_determinant_tournament_geometry_20261207/README.md), and [marked two-edit splices](../magic_square_marked_splice_20261206/SPLICE.md). The race now lists **at most 18 Maker moves** on the infinite plane as Lean Verified. This is an upper bound, not a minimum-move assertion. The following is a local structure theorem/check, not a new strategy from the empty board.

## 1. The exact universal word test

Over any fixed commutative coefficient ring, take a nonzero polynomial in noncommuting letters and select an ordered word w=a_1...a_d with nonzero coefficient after like words have been collected. On the marked path 0→1→...→d in the transitive tournament on d+1 vertices put the 0/1 matrix of letter X on the adjacent edge (i−1,i) iff a_i=X; every other entry is zero. The (0,d) entry of a monomial is 1 exactly for w: smaller lengths stop too early, longer ones run past the end, and only the correctly labelled word survives. Hence the entry of the polynomial recovers precisely that coefficient. Detect a nonzero constant, if selected, on a singleton with all letter matrices zero. This needs several **marked arc masks** on a shared tournament and arbitrary order as the degree grows. It is not true of feeding one ordinary unmarked tournament adjacency matrix into every variable, nor does it prove fixed-size matrix identities or lower complexity bounds.

Concatenation becomes matrix multiplication because phases are aligned at the same named intermediate vertex. This is the precise sense in which a directed snake can carry a noncommutative word.

## 2. On the literal Snaky board, the mask causes the commutator

Snaky is the six-point path (0,0),(1,0),(2,0),(3,0),(3,1),(4,1), with translations and all eight square symmetries admitted. Maker wins by occupying its six cells, not by personally visiting them in path order. The order is geometric. For a finite Maker set M, E_M and N_M are directed unit-step matrices with **both endpoints in M**, east and north. Then

    (1ᵀ E_M³ N_M E_M 1)

counts copies with this particular orientation. Each word travels monotonically in two perpendicular directions, so no repeated cell can inflate the count. Sum over the eight transformed direction pairs for the full number of copies. The shape has no nontrivial square symmetry up to translation: its unique four-cell line must stay a line and the short extension singles out one end and one shore. Each of the eight oriented traversals here starts at the designated end of the long line, so it counts each copy once.

Unmasked E,N on the infinite board commute as translations: both E³NE and E⁴N arrive at (4,1) from (0,0). They trace different six points. After masking, the commutator at a diagonal of a unit square reads exactly the two possible intermediate cells:

    [E_M,N_M]_(z,z+e+n)
      = 1_M(z) 1_M(z+e+n) [1_M(z+e)−1_M(z+n)].

Also E_M³ N_M E_M−E_M⁴ N_M = E_M³[N_M,E_M]. On the actual Snaky support, the entry from (0,0) to (4,1) is 1: after three steps, (3,1) is owned but (4,0) is not. This is the grid analogue of a [tournament splice](../magic_square_marked_splice_20261206/SPLICE.md) in which the signs/counts of separate moves do not determine their ordered composition. The occupied positions are essential, not only the net displacement.

## 3. Exact six-stone threat census

Two distinct Snaky placements share at most four cells. If the long directions are perpendicular they fit in two rows versus two columns, with at most four intersections. If parallel, long lines in different rows give at most four overall (if their rows cross-match, at most two per row). If the long lines occupy the same row and overlap in at most two cells, the shorter lines add at most two. If the long overlap is exactly three, the starts differ by one; extensions in the same direction overlap in at most one cell and extensions in opposite directions are disjoint. If the long lines coincide, their short lines coincide only for the identical placement; otherwise the short lines are disjoint. The bound is attained.

A threat is a legal empty cell that completes some placement. Two **distinct completion cells** are necessary and sufficient to force a win on the next Maker turn from a nonterminal position with Breaker to play. (For two or more threats, any single Breaker move leaves one; with just one, Breaker claims it.) Thus five stones can never make a double threat: two pieces would need the same five owned cells. On six Maker stones any double threat must arise by taking the four common cells of two placements and one cell from each of their disjoint two-cell tails.

This reduces the entire board to a finite catalogue. Hold the first copy fixed, align any of its six points with any point of any of the eight orientations of the other, deduplicate placements, and keep exactly the overlaps of size four. There are eight possible other copies before swapping the two copies; choices of tail cells generate **19 six-stone fork types** up to translation and square symmetry on an empty Breaker board. Counting distinct completion cells again against *all* touching copies gives 18 types with two threats and one with four; no type has exactly three. The four-way type is

    M = {(0,0),(0,1),(0,2),(1,2),(1,3),(1,4)}
    holes = {(0,−1),(0,3),(1,1),(1,5)}.

That staircase is a preterminal position, not a win yet. Breaker occupancy can kill some threats, and the census does not promise that Maker can force the board to reach a type. On any board with exactly six Maker stones, also with arbitrary Breaker occupancy, the maximum is still four: ignoring Breaker could only increase the number of distinct legal threats, and every double-threat Maker set is in the catalogue. No label is inferred from the fact that Snaky has six cells and a path has five steps, or from the older 21-move upper bound sharing a number with Chan–Pak.

## 4. A strategy state is an antichain of named residual targets

On a fixed finite support of allowed targets (possibly sitting in the infinite board), discard any target touched by Breaker. For each surviving target remove its Maker-owned cells. Keep just the inclusion-minimal residual sets with their **actual cell names**. An empty residual is terminal for Maker. Maker deletes his chosen cell from each residual; Breaker deletes every residual containing her choice; re-minimize. These operations respect inclusion: when Breaker kills a smaller residual she kills all its supersets, and when Maker shrinks a smaller residual it stays inside every surviving larger one. So the minimized update commutes with forgetting the supersets. A cell outside the active union can never return to that union and acts as a pass; this is exact for chosen finite support on an infinite board, where off-support legal cells always exist. On a fully finite board, retain the supply of legal off-support moves if pass availability matters. Discarding the rest of all Snaky copies on the plane can certify a Maker strategy inside a support; it is not a lower-bound reduction for the full unrestricted game.

The one-turn test reads distinct singleton supports. Counts do not suffice: two geometric copies sharing a singleton give one threat, not two. Counts of residuals of each size do not suffice either; the shared labels determine whether one Breaker reply kills many continuations. This is the constructive link to the repo's marked cuts: before choosing a source or a seam, keep the actual finite alternatives and their common obstructions, and only then collapse identical or dominated continuations. The next Snaky experiment suggested by this local theorem is a backward search for forcing cards that feed the unique four-threat shape (or a subset of its spare threats), benchmarked against the existing 18-move strategy. No Chan–Pak selector follows from this observation.

## Check

Run node check.js. The anchoring enumeration proves the finite fork census and checks the directed word-entry test for all words on two symbols of length at most five. The program enumerates local boards, not full adversarial strategies.
