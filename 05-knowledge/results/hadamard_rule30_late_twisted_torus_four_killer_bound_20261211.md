# Two four-killer constraints are exact 68-row twisted torus covers

December 11, 2026. This strengthens the necessary row count for the three fixed rotation schedules in the [24-phase construction](https://github.com/eliottcassidy2000/math/blob/0dfe05ad9a143ecf636c808d132a0d70dceb5e12/05-knowledge/results/kaczynski_rule30_nim_three_rotation_schedules_for_24_late_reads_20261211.md). The bound is **at least 201 actual rows** for pairwise independence with those schedules. It does not claim 201 suffices, or a lower bound for other schedules.

## Keep the four-killer set as a parallelogram

Use exponent coordinates relative to the Nim-field generator 18, in G=Z/255. A normalized Walsh mode with killers only in one schedule requires its selected exponents to hit every translate of that killer set. Equivalently, after reflecting the selected set if necessary, cover G by translates of the killer set.

The outer schedules have exclusive patterns, up to translation, {0,151,185,221} and {0,34,70,104}. In G both are exact parallelograms {0,u,v,u+v}:

    (u,v)=(185,221), (70,34), respectively.

In both cases ord(v)=15, u generates G/<v> of order 17, and 17u=5v. Project the covering onto the 17 cosets of <v>. If a_j is the number of selected starts in coset j, the underlying coset has 15 points but receives only 2(a_j+a_(j−1)) total incidences. Thus a_j+a_(j−1)≥8 for all j. Summing gives **at least 68 starts**. At equality every inequality is tight, so the odd 17-cycle forces exactly four starts in every coset. This improves the previous 65 lower bound on *both* outer schedules.

The middle schedule still requires at least 65. Its four-killer pattern is {0,31,62,137}. With 64 rows the covering multiplicities would be one everywhere and two at just one residue. Evaluate in F₁₁ at 3, of order five: the projected four terms are 1,3,9,9, whose sum is zero, whereas a uniform cover plus one monomial has nonzero value. Hence 68+65+68=201.

## The exact 68-start pack for each isolated outer obstruction

Write a point as ju+iv for 0≤j<17 and i mod 15. Inside coset j, the starts in its own four-set and the preceding coset's four-set (with the boundary shifted by five) have to cover C₁₅ with eight consecutive pairs. Consequently the two four-sets are disjoint and their union is one of the 15 translates of the eight-start pattern whose steps are seven gaps of two and one gap of one. This gives a small state graph on four-subsets of 15, with terminal state coupled to the initial state by the shift −5 mod 15.

An explicit 17-coset witness, whose entries are bit masks of the selected i-coordinates, is

    43,10880,43,10880,43,10880,43,10880,43,10880,43,10880,
    85,21760,170,10753,340.

The same masks, read in the two different (u,v) frames, cover all 255 points in each case. The replay finds 11 admissible initial four-set necklaces out of 91 and checks the two actual covers. This sharpness is for each isolated constraint, not for the remaining Walsh modes.

## A separate quotient-bank calculation

If the selected weights in each schedule are required to be unions of entire exponent classes mod 5, the exact minimum is 10 classes, or 510 rows. For example the three retained residue sets are {0,2,4}, {0,1,2}, {0,1,2,3}. Projecting normalized killer sets and closing under the five simultaneous shifts gives 7,237 distinct demands; the full 15-bit subset closure gives 210 minimizing banks. This is a more restrictive model than the arbitrary 395-row construction. The point of the quotient progression is that it can certify concrete physical cover costs without testing all 255 translates separately.
