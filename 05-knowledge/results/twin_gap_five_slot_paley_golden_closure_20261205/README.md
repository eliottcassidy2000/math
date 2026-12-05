# Five surviving slots: the mod-5/mod-7 clocks and a one-arc golden closure

This continues the [twin-center gap wheel](../twin_centers_gap_wheel_and_square_relay_20261205/README.md), and compares it with the [golden quintic regular packets](../golden_quintic_recursive_colors_20261203/PACKET.md) and [five-site open pentagram](../five_site_fermat_lifts_20261203/CUTS.md). The longer integer gap strings below are only local or conditional. The actual five-site tournament data are unconditional.

## The same two excluded marks in different clocks

Avoid the two residues ±1, because one twin endpoint would be divisible by the modulus. In step coordinates at prime p, the excluded two marks split the cycle into paths of lengths d−1 and p−d−1, where d is the least positive residue of 2g^−1. Thus:
- 36 mod 5 is step 1, with surviving paths 0 and 2→3. Three consecutive centers are impossible outside the small prime exception.
- 30 mod 7 is step 2, with a single maximal path 3→5→0→2→4, giving five centers (four jumps), unique start 3 mod 7.

Label the latter five slots by j=−2,−1,0,1,2 with physical residue 2j mod 7. On the same abstract labels the mod-5 gate keeps 0,±2, corresponding to physical residues 0,3,4. Negation gives a fixed central mark and two swapped pairs on the five labels; the three-site view keeps that fixed mark and the outside pair. The two actual moduli remain different; this is an identification of marked slots.

For joint gap words a one-sided append of 36 to four 30s is locally possible: at 5 the left start must be 2, and at 7 it must be 3 for [30,30,30,30,36] or 2 for [36,30,30,30,30]. At 11 the possible respective left starts are {3,6,9} and {0,3,6}, with no further prime obstruction since only 12 endpoint shifts occur. Both words are therefore conditionally realized consecutively by the CRT plus prime-tuples argument from the earlier note. But [36,30,30,30,30,36] is forbidden by the mod-5 gate: 30 cannot reset the state at 5, so that word needs the forbidden third consecutive residue. Mod 7 alone passes the two-sided word.

## Closing the five-slot tournament

On the physical residues use Paley 7 with positive differences {1,2,4}. In the order (3,5,0,2,4), all consecutive arcs are forward. For non-wrapping rank differences d=1,2,3,4 the forward orientation signs are (+,+,−,+). Reverse only the endpoint chord 3→4. Now signs are (+,+,−,−): exactly the regular circulant on five ranks with differences +1,+2. The cycle declaration here is a new local adjacency on the same five marks, not a claim that integer prime-midpoint strings become cycles. This is one of the four translation-invariant orientations in the golden quintic's marked packet, under identification of rank with the affine labels. No field isomorphism or prime statement follows. The repair is the only one-arc change giving regularity, since the endpoints are the only vertices with degrees 3 and 1.

On the three ranks retained by the mod-5 gate the order is (3,0,4). Before the flip it is transitive; after the same flip it is a directed triangle. Thus the three- and five-site readings of the closing arc are both exact.

Use the fixed-spine mask with forward=1 and lexicographic off-spine edges (02,03,04,13,14,24). The open induced board is 45; closing it yields 41. Complementing just the off-spine edges gives 18 and 22. Negation in mod 7 reverses the rank order and reverses the arc orientation; all four masks are axis-fixed. Exact enumeration of the 120 permutations yields

    mask              45  41  18  22
    Hamilton paths    13  15  15  11
    automorphisms      1   5   5   1
    tilings in class  13   3   3  11

The 41 and 18 regular masks are isomorphic by multiplying rank by 3 on the cyclic labels. Thus two blue lines (45↔18 and 41↔22) form a 13-tiling → 3-tiling → 11-tiling chain on three classes. The closure bit and complement commute on marked masks but the closure response changes from +2 to −4 after complement, with mixed difference −6. This supplies an explicit arithmetic origin for the earlier open-pentagram 13/11 split and distinguishes the regular 15-path count from its three tilings.

## General seam count

For prime p≡3 mod 4 and step g≡±2 mod p, the survivor path has n=p−2 labels. Its induced Paley orientation is translation-invariant cyclically in the ranks only if the signs on distances d and n−d are opposite. With χ the quadratic character mod p the bad distance test is χ(d)≠χ(d+2), independent of the sign of g. The sum over all d of χ(d(d+2)) equals −1: complete the square and count (y−x)(y+x)=−1. There are (p−1)/2 sign mismatches away from zeros; among these remove d=−1, whose sign product is χ(−1)=−1. Thus (p−3)/2 mismatching distances remain, or (p−3)/4 paired distance types. For each bad distance type indexed by 1≤d<n/2 there are n−d arcs of one distance and d of its complement. One must flip an entire group; flipping the smaller gives the minimum. Consequently the exact minimum number of reversals needed for a circulant in the prescribed rank order is
    Σ_{1≤d≤(p−3)/2, χ(d)≠χ(d+2)} d .
The first p=7,11,19 give costs 1,6,12. The five-site example is the sole nontrivial one-flip case in this family. The count is for circulants in the prescribed order, not for arbitrary regular tournaments.
