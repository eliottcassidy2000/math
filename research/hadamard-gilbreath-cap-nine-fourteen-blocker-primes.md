# The rigid 330-span cap-nine word needs exactly fourteen extra blocker primes

Use the [rigid length-28 word and forced CRT phases](https://github.com/eliottcassidy2000/math/blob/9ede0209c24cf465d2ea4c61cdd34836ee3e6564/research/gauss-gilbreath-cap-nine-extremal-shape-and-crt-rigidity.md). In either orientation, **14 distinct primes above 17 are necessary and sufficient to cover the 31 remaining holes without touching the 32 selected sites**. Sufficiency is a residue construction, not an actual occurrence: primality of all selected sites would follow infinitely often from Dickson on the resulting progression. The lower bound applies to any genuine occurrence starting above 165, so no blocker can equal a selected prime.

## Obstruction: at most four triples

Use half-offsets x, so the actual entries are n+2x. A prime assigned to any hole covers just its residue class of half-offsets. Give each hole to just one of its blockers. No class avoiding the selected sites contains more than three holes; the complete list of triples, with prime labels, is:

    19: 69 88 126 ; 18 94 151
    23: 25 48 94
    29: 1 30 88  ;  6 93 151
    31: 30 123 154
    37: 49 123 160
    43:  6 49 135

Only primes at most 165 can cover even two holes. To see at most four disjoint triples with distinct labels: if 37 is used, both 31 and 43 are out. If 37 is not used, five triples would require all five other labels. Then 23 forces the first 19 triple, which forces the second 29 triple, which conflicts with 43. Thirteen labels therefore cover at most 2·13+4=30 holes.

## Exact certificate

For the forward orientation, the following 14 labels partition the holes. Reduce each half-offset class mod its label and impose n+2x=0 there.

    19: 69 88 126        23: 58 81        29: 6 93 151
    31: 25 118          37: 49 123 160   43: 66 109
    47: 45 139          53: 48 154      59: 1 60
    61: 18 79           73: 21 94       101: 34 135
    103: 30 133         149: 4 153

The joined CRT class is n ≡ 130572716189415553025526376211 mod 161848570332357840147249318285. Reflect x ↦ 165−x and n ↦ −330−n for the reverse. The selected forms are jointly admissible: fixed primes touch none of the sites; up to 31 the remaining primes inherit admissibility from the known site residues (none are unassigned up to 31), and for every larger prime there are only 32 sites. Thus no assertion of actual consecutive primes is required for the modular optimum.

Replay the complete triple list by building S from 0 and the cumulative digits of 3732184878487626781518151878489. Take H to be offsets outside S in [0,165] for which 72461+2x is coprime to 255255. Enumerate primes 19≤p≤165 and residue classes r mod p disjoint from S; print H∩(r mod p) if it has size at least 3. This also verifies that no four-hole class was omitted. Test the displayed partition by the identical congruence test and a union count.
