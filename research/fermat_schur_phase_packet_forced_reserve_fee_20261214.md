# The exact cost of forced reserves in a two-sheet Schur phase packet

The [relative-phase packet](https://github.com/eliottcassidy2000/math/commit/439131ce0fa46113f08d05903863f2d19ac71a9f) has two sheets of c columns, c odd. At center t one stagger triple uses (t,+),(t−1,−),(t+1,−); the sign-swapped triple is allowed too. In the [index-two absorber](https://github.com/eliottcassidy2000/abstract-structures/commit/9d2cd1e319eb6b3056e6b3e022b0b5922adc8fa9), a complete opposite pair in column t can absorb an old orbit. Here we keep the actual location of each required absorption and optimize within these specified triple templates.

## Exact boundary formula

Prescribe a nonempty set B of columns whose opposite pairs must be used for absorptions, using distinct external reserves when more than one is prescribed. Let L₁,…,L_|B| be the cyclic lengths of the runs of unmarked columns after deleting B, including length zero. The optimum is

    |B| + 2 Σ_i floor(L_i/3).

No stagger triple survives across a puncture: its footprint is three consecutive columns. In each run color the columns by coordinate mod 3. Every stagger triple uses one of each color, and the rarest class contains just 2 floor(L/3) cells. Taking both stagger triples in each of floor(L/3) disjoint blocks of three attains it. This is an exact local formula with a closed certificate, not a heuristic based on the area of a cover.

For **one** marked reserve, the optimum without requiring absorption is floor((2c+1)/3): if c≡1 mod 3 absorb and tile the remaining path; otherwise leave the old orbit and use the optimal unpunctured cycle. Requiring absorption attains the same value when c≡1 or 2 mod 3, but costs **exactly one triple** when c≡0 mod 3. Indeed the forced count is 1+2 floor((c−1)/3). At c=1 use just the absorption; the stagger relation at that size does not give three distinct cells.

For b≥1 prescribed absorptions, if their positions can be chosen freely, place them consecutively, giving b+2 floor((c−b)/3). The loss for actual prescribed positions is
    2 [floor((c−b)/3) − Σ_i floor(L_i/3)].
This compares the same number of mandatory reads. Order and mere count are insufficient: with c=7 and b=2, adjacent holes leave a run of length five and permit four triples; holes leaving runs of lengths two and three also permit four, whereas runs of lengths one and four permit four as well. With c=9 and b=2, adjacent holes leave seven and give six triples, while two holes leaving runs of lengths two and five give four. The run remainders are the useful register.

## Literal arithmetic can repair the template's deficit

The obstruction is **not** an impossibility theorem for all Schur triples. In the modulus 511=7·73, take the local orbits of 1 on each factor, both second-coordinate sign sheets, plus the pure 7-orbit of 1. Their phase length is 3. The template forced to absorb allows one triple, yet the literal relations
    365+64=429,
    274+36=310
give two disjoint Schur triples even while absorbing, modulo 511. The term 365 has CRT coordinates (1,0); all other listed residues lie in the indicated mixed packet, and their doubling orbits are distinct. To verify by hand or machine, take the minimum label among the doubling iterates of each residue: these six minima are distinct. The second relation exploits incidences omitted by the phase template. This small counterexample separates a precise local obstruction from a false claim about the full arithmetic hypergraph.

## Transfer test

The [Gilbreath atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) already distinguishes covering the orange cells from routing all required inputs without overlaps. The `length mod 3` cut charge above is a candidate model for that difference: retain the position of a forced cut, not just how many cuts occurred. To be useful there it must be proved that each admissible Gilbreath piece passes the same three residue colors and cannot cross the required cut. No such statement for actual consecutive primes follows here, and no absolute-shtuka comparison is asserted.
