# Exact clock packing on a divisibility chain, even with incomparable bins

December 11, 2026. This extends the seminar's prime-power tower test to arbitrary sector chains. The distinction is between an actual size chain and the eligibility priority it induces.

## The rule

In the one-free-orbit abelian clock problem write the normalized observer budget as h (the common primary multiplier is L). A sector of degree e can use an irreducible time bin of degree b exactly when b divides e. In volume units its size is e and each such bin has capacity b h. Let I_b be the number of nonzero irreducible bins of degree b.

Suppose the degrees that actually occur form a chain e₁ | e₂ | ... | eᵣ, not necessarily consisting of prime powers. For each active bin degree b let τ(b) be the least i with b | eᵢ. The eligible sector types of b are precisely the suffix from τ(b) onward. Pack sectors from largest to smallest. For each sector pick a residual fitting bin of largest τ, NOT necessarily of largest numerical degree b. Ties are arbitrary. This is an exact feasibility test.

Proof: maintain agreement between the greedy prefix and a feasible assignment. If the next item of weight e is assigned to a different bin B in that assignment, move it to greedy bin D. Since B was a fitting choice before the move, τ(B) ≤ τ(D). The unfixed items at D therefore can all move into B, and have weights in a divisibility chain ending at e. If there are fewer than e volume units there, move them all. Otherwise some subset has exactly e units: combine groups of the smallest available weight into bundles of the next weight, discarding a remainder at each scale; the count of full e-bundles is the floor of total volume divided by e. The removed items fit in B's vacant e-slot, and D now fits the item. This maintains agreement. If no residual bin fits, no extension of the prefix exists.

Before servicing size e, all previous items weigh a multiple of e. For a bin class b with used volume W_b, available e-slots are therefore exactly I_b floor(b h/e) − W_b/e, irrespective of how earlier items were distributed. Process aggregated bin classes in priority order. Testing one h takes O(r B) arithmetic operations after sorting B active bin degrees; binary search gives the optimum. Sector weights, bin counts and allocations need not be enumerated one at a time.

## A genuine finite-field failure of numerical degree priority

Take K=F₃ and H=C₇² × C₁₃³, with trivial primary part. The orders of 3 modulo 7 and 13 are 6 and 3, respectively. The character orbit inventory at degrees (1,3,6) is (1,732,17576), by separating characters trivial and nontrivial on the C₇² factor. The bin counts in degrees (1,2,3,6) are (2,3,8,116), by subfield inclusion–exclusion.

Here degrees 2 and 6 are just as restrictive as each other: they only accept degree-6 sectors. Degree 3 accepts both degrees 3 and 6. The exact observer count is 148. At h=148 assign 17168 degree-6 sectors to degree-6 bins, 147 to degree-2 bins, and 261 to degree-3 bins. That leaves 662 degree-3 places in the degree-3 bins. Place the remaining 70 degree-3 sectors in degree-1 bins, which start with 98 degree-3 places and retain space for the trivial sector. At h=147 the same exact greedy allocation leaves at most 422+98=520 places for the 732 degree-3 sectors.

Raw largest-degree-first skips degree 2 until it is too late. At 148 and 149 it puts respectively 408 and 292 degree-6 sectors into degree-3 bins; at most 466 and 706 degree-3 sectors fit afterward. At 150 it finally succeeds. This is not a failure of a divisible-size exchange: it is a failure to identify which eligibility relation must govern the exchange.

## Replay

The companion replay tests 59,904 small allocations against exhaustive search, then checks the finite-field separation. The restriction to a chain of sector sizes is essential to the proof; no claim is made for arbitrary incomparable sector sizes.
