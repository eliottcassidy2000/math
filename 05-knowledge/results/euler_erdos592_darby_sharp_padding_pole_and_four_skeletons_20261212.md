# Darby schedule padding has an exact dominant pole, from four skeletons

Use [the symmetric three-projection schedules and product automaton](https://github.com/eliottcassidy2000/math/commit/42a01ab9326c70fdf0e1e11b51d4a6e6fd062960): AB demands E(p,k) and AC,BC demand E(q,p−q), for p>q≥0 and k≥1. The expression E(s,j) means nine alternating letter runs with the first letter's three interior runs fixed to u^j, u^s t u^s, u^j; all six remaining runs are wildcard runs that must include a box b. Let W(z) count full marked words by total length. Then the dominant pole is exactly order 13 at z=1/3 and
lim_(z→1/3) (1−3z)^13 W(z) = 4·3^(−4p−2k−2).
The full denominator divides (1−3z)^13(1−2z)^13. No assertion is made that the second pole has full order; leading contributions there can cancel.

## Counting wildcard regions without counting every automaton step

A maximal one-letter block can have a repeatable wildcard state only when its two projected runs are both wildcard. Markers u and t can loop while a box is still needed, and all three markers can loop after a box is seen. Each such global block contains at most one loop-state of each type: no other letter can be read within the block, and the first box simultaneously marks all currently relevant projected runs. More generally two wildcard blocks for the same letter must use different pairs of projected runs, since a separating other letter advances at least one projection.

- A can have only two wildcard blocks: the first A run in AB cannot overlap the last A run in AC, since C cannot appear before B under BC; the reverse end is the mirror. Only the matching two exterior A runs are possible.
- B can have at most four wildcard blocks, one per AB B-run. It cannot encounter both exterior BC B-runs while still in the same AB B-run: that would put the entire C span inside an A-free interval, compressing every C into one AC run.
- For C the overlap of four AC C-runs and four BC C-runs traces a monotone walk in a 4×4 grid. It can visit at most seven distinct pairs.

Hence 13 is the upper pole order for each loop type. Reaching seven C blocks forces a unit-step path from the first pair of C-runs to the last; between successive C blocks exactly one whole internal A or B block occurs. Thus the three A blocks between the first and last C contain all of the AC interior mass, including its triangle mark. No intervening B block can lie between any of those A blocks: an AB B-run bounded by such A's would have no box (BC forces every B in the C span into its box-free exact interior). The three A blocks therefore form an uninterrupted group in the six-block schedule. The three B blocks may split around that group at exactly four positions:
B^j A A A B^(3−j), 0≤j≤3,
where an A or B denotes the next fixed internal block of that letter, not a single physical letter. The A group must be the central AB A-run: it contains the triangle mark, excluding both u-only flanks, and it occurs after the first B and before the last B, excluding the exterior A's. Its length is exactly the length of the central AB run.

## Four contributions, each with thirteen independent free lengths

For each of the four internal arrangements, use the same exterior structure
(A box-run, B box-run, A u^k, B box-run)
before the first C, and its mirror after the last C. Put a C block in every gap of the six-block arrangement, including the two ends. This is a legal word when each of the thirteen wildcard blocks includes a box; the three projections have exactly their demanded runs. In fact these are all 13-region skeletons: the central AB A-run has been accounted for, leaving its two flanks and the two exterior A/B arrangements. No fixed-length position in a wildcard block is forced beyond the box tests.

For the dominant coefficient allow every one of those thirteen blocks to be a nonempty arbitrary word in its three marker labels. Its factor 3z/(1−3z) has normalized leading coefficient 1. The finite set of invalid choices in this relaxation is described as failure of some projected box test, which forces every contributing block of that run to omit b; thus it loses at least one order at 1/3. The fixed letters in the six internal blocks total 4p+2; the two exterior flanks add 2k. Each of the four skeletons therefore contributes 3^(−4p−2k−2) to the dominant coefficient. Any other accepted automaton path uses fewer than thirteen 3-loops and does not contribute.

Consequently if w_N is the number of legal marked words of length N, then for fixed p,q,k,
w_N ~ [4·3^(−4p−2k−2)/12!] N^12 3^N.
The expression is independent of q. These are abstract marked schedule counts, not claims about which of them lift to a padded ordinal witness or solve the unrestricted prize problem.
