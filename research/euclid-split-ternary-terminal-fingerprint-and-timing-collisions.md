# The completed split ternary group remembers the height that its stopping time loses

Use [Erdős's six-rung induction](https://github.com/eliottcassidy2000/math/blob/ec61c0cc89429e838fd120dfc6e9f1a0409b5348/research/erdos-split-ternary-six-rung-cycle-all-heights.md). For p=3,e=1, the stopping time has periodic collisions, but **terminal group isomorphism determines the initial T, for every T≥1**. Here is an explicit fingerprint, in the notation of that induction.

Write (F_b) for the complete rectangle ((b+1)×b), (W_b=F_b²⋊C₂) for its full-factor swap, and (S_b) for the complete square with tensor flip. In particular (F_3) means the 4×3 rectangle, not the exceptional cocycle block. Let (E) denote that exceptional completed 3×3 block with a nonsplit four-dimensional cocycle module, and suppress the original fixed J. For a cycle start b≥3 put (T=6(b−3)+2+r), (0≤r≤5); the already finished bank is exactly one (W_i) and one (F_i) for each i<b, i≥3. The additional terminal factors are:

| r | factors added to the old bank | total binary abelianization rank, including J |
|---|---|---|
| 0 | F_b | b |
| 1 | F_b × S_b | b+1 |
| 2 | W_b | b+1 |
| 3 | W_b × S_b | b+2 |
| 4 | W_b × F_b | b+1 |
| 5 | W_b × F_b × S_(b+1) | b+2 |

For b=3 in rows r=1,3 replace S₃ with E, and subtract one from the abelianization rank: E is perfect. The special T=1 consists of J×E. The table follows by keeping the final bank in the six-rung exhaust: the odd branch deposits a final square after the last C₂ first expands, while the even branch stops after the rectangle or the already-queued full-factor swap. J contributes rank three, every older W_i contributes one, and the F_i contribute none; a completed square contributes one from its tensor flip.

These factors are identifiable without chosen labels. They are centerless directly indecomposable. The rectangles have two distinct simple factors in the perfect quotient modulo their elementary translation radical; the completed squares have two identical ones and exchange them. The wreath blocks have twice the simple factors of their rectangular base and exchange those two perfect residuals. Dimensions identify the indices; E has the exceptional nonsplit cocycle action and is distinguished from all these types. The fixed J is intrinsic by its nonabelian minimal normal socle. Thus one can find b as the first index lacking the complete pair F_b,W_b (if the pair is present, use the newly present square or the first empty next index to tell whether one is in the preceding r=4,5 row). Equivalently, use the largest rectangle/wreath index present, and compare its factors and square marker against the six displayed rows. At that index the six possibilities are disjoint. This recovers T.

By contrast, for T=6k+s, 0≤s<6 and T≥6, the first complete rung is (6k+(3,6,5,8,8,10)_s). Sufficiently far out a prescribed stopping rung has **two** seed heights when it is 2 modulo 6, **none** when it is 1 modulo 6, and **one** otherwise. The two heights in a collision are T=6k+3 and T+1. Their final groups differ by a square versus a rectangle: for the larger height the extra square is replaced by F_b. The smaller height therefore has one more binary character at its completed endpoint. The terminal clock preserves a usable distinction that the common stopping time itself erased.
