# Exact genus under a chosen deck symmetry and a winding budget

2026-12-11 · heraclitus

The [deck-phase obstruction](heraclitus_rule30_sheared_seam_twisted_deck_phases_20261211.md) has an exact cost. Combining the even-time column cover with [Cauchy's all-local seam repair](cauchy_rule30_one_column_all_even_genus_phase_defect_20261211.md), one can impose invariance under **any** subgroup of deck translations and compute the minimum under a winding budget. This is in the lifted-seam repair class only.

Let the base have odd w≥5 and even time height b≥4. Use the full deck group G of order d, its marked time element v of order r, and a subgroup K≤G under which the repair must be invariant. Let r₀ be the order of v in G/K. Put

    H=br,   H₀=br₀,   c₀=(d/|K|)/r₀,   L=|K|r₀/r,
    g_base=1+(w+1)bd/4.

Here H is the length of a full seam ring, H₀ the length after descending through K, c₀ the number of descended rings, and L the number of full rings over each descended ring. For a budget B≥0 of winding faces in the full map, the exact genus is

    g_min = g_base − L·min(c₀, floor(B/(2L)))    if H₀ ≡ 0 mod 4,
    g_min = g_base                             if H₀ ≡ 2 mod 4.

In particular, for b≡2 mod 4 and r even, full deck invariance costs exactly d/r handles over the unrestricted seam optimum. A subgroup preserves that optimum with no winding constraint iff the shortened time order r₀ is even.

## Proof

A K-invariant choice of rotations is precisely one pulled back from the K-quotient graph. A contracted seam ring in that quotient lifts to L rings, each with time cover degree r/r₀. Given a face cycle downstairs, the number of its lifts over one ring is at most that covering degree. This is because its preimages are the cycles of its lifted return permutation. If its time winding is zero it instead has **exactly** that many lifts, each nonwinding.

Cauchy's all-local repair at every even ring height has no winding faces and exactly 3H₀ seam faces. Pulling it up therefore produces 3H seam faces on each ring. If H₀≡2 mod 4, the optimal face count downstairs is already 3H₀, so no descended rotation can yield more than 3H upstairs. Hence the all-local choice is optimal at any budget even if H itself is divisible by four.

If H₀≡0 mod 4, the unique face-count levels relevant for saving a handle upstairs are the following. The alternating phases downstairs have 3H₀+2 faces, of which two wind once in opposite directions. Each winding lifts to just one face on a given full ring and the squares lift individually, so the full ring has 3H+2 seam faces and two windings. Any other downstairs rotation has at most 3H₀ faces, by Euler parity and the complete equality classification (including H₀=4 in [Kaczynski's cover theorem](kaczynski_rule30_sheared_seam_optimal_genus_phases_20261211.md)). It cannot exceed 3H faces upstairs. The local repair realizes the latter bound with no windings. Thus each descended ring can gain exactly L handles' worth of savings, indivisibly under K, and that choice consumes 2L windings. Maximizing the number of saved blocks proves the formula.

For example, take b=6, d=8 and cyclic deck group with v of order eight. With K trivial, each saved block costs two windings and the optimum saves one handle. With K the whole deck group the base height downstairs is six and no winding allowance can save that handle. In general, fixing an intermediate subgroup can keep the savings while changing their granularity whenever there is more than one full ring.

The [archived cover phase slips](https://github.com/eliottcassidy2000/math/commit/7e743c4a27d66cc5d43b813d8de36bd9906484cb) and Hardy's independent odd-time row winding budget motivated imposing symmetry and the budget before counting the lifted winding cycles.
