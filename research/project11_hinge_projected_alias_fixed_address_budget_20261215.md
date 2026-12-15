# Losing the residue separation raises the fixed phase-address budget

**Exact at the finite mod-25 interface.** Work in the actual [five-phase affine chart](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md). Pick a multiset of phase addresses before the residue separation t is known. After t is revealed, assign the local scalar covector at each reserved phase; repeats are permitted. The address multiset must support Hamming distance D from the affine reference to every common lifted digit. This is a reservation model, not a fully blind bank with fixed numerical covectors.

- A known separation costs **2D + (D mod 2)**.
- Either of two separations, with the same address schedule for both, costs **ceil(7D/3)**.
- Any of the four nonzero separations costs **ceil(5D/2)**.

The ambiguity is real in the [475-report projection](https://github.com/eliottcassidy2000/math/blob/9367291bd73f12ebd52fbefb10fb7c94bc2225be/research/project11_actual_quotient_two_form_projection_collision_spectrum.md). For the reported optimal projection (v−4u,w−4u), the projected first-digit pair (3,0) merges (d,e)=(1,4),(2,1), whose separations are 3 and 4. Pair (4,3) merges (3,2),(3,4), whose separations are 4 and 1. Both hide the central phase c=2t+1. Each collided off-diagonal stratum fills the full second-digit pair fiber, so retaining the second digits of these two reads does not remove the ambiguity.

## Why it reduces to integer loads

For center c, the maximal compatible proper phase subsets are its two opposite triples and the four cross-pairs consisting of one phase from each opposite pair, excluding c. If a load vector n assigns the reads, the sum over the complement of every such subset must be at least D: one lifted digit matches the full planes of that compatible subset. Conversely choose one transverse covector per phase in a complement to the common normal and repeat it as prescribed. Exactly the same compatible subsets occur for those scalar equations; a missing common-normal constraint can always be imposed by adjusting a direction annihilated by the whole transverse complement. Thus the complement inequalities suffice.

**Two centers.** An affine change of phase labels preserves the pair partition and sends any pair of centers to {2,4}. The complement constraints include the pairs 04,12,03,13 and the triple 234 (digits denote phase addresses). Weight the first two inequalities by 2/3 and the last three by 1/3. Every phase has total weight one, proving n_total≥7D/3. For D=3m use m(2,2,1,1,1) in phase order 0,1,2,3,4. If the remainder is one, add (0,0,1,1,1); if two, add (1,1,1,1,1). These vectors satisfy all complement inequalities for the corresponding base and remainders, so sums do too.

**All four centers.** The centers are {0,2,3,4}; the pair constraints are all unordered phase pairs except 02 and 34. In particular 0–1–3–2–4–0 is a 5-cycle and summing its inequalities gives 2 n_total≥5D. If D=2m use m on every phase. If D=2m+1 use m on 0 and 2, and m+1 on the other three phases. No required pair contains both light locations and every required triple contains at least one heavy location. This attains the ceiling.

Thus one erased reply costs 4 addresses when the separation is marked, and 5 when either merged residue pair is possible. One erroneous reply per hypothesis costs 7 with a known or two-way separation, and 8 with all four possible. These are fixed reservations only. Charging the extra measurement that identifies the separation, or requiring the same numerical covector before revealing it, changes the experiment.
