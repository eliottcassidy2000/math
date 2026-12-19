# Corridor compression depends on cut-mass span, with a sharp large-prime budget

This sharpens [Riemann's exact multiprime corridor receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/7e246a8934d360a1903212905ace5c7becfa2340/research/riemann-pinned-tree-multiprime-corridor-compression.md). Keep s distinct primes and an unweighted corridor, with cut masses in an integer interval [a,a+L] where L≥1. The valuation of each edge at q is v_q binom(P,z), P≥a+L. The exact joint valuation vector can be preserved, with the same outside masses, using **O((s+1) log(2(s+1) log(2L)))** distinct cut masses. The bound depends on the *span of available cut masses*, not the corridor length and not global capacity P. If every tracked prime exceeds L, **at most 2s+1 masses suffice, and this is sharp for every s**.

## High digits change on only two cuts per prime

For each q choose k_q with q^(k_q)>L minimal, k_q≥1. The valuation is the sum over j≥1 of the indicators z mod q^j > P mod q^j. For j≥k_q the indicator can change from z to z+1 only when z+1 or P−z is divisible by q^j, hence in particular by q^(k_q). Across the whole interval there is at most one step of each of those two kinds. Split the allowed masses at their union over primes: at most 2s+1 integer intervals. On each such piece, for each q the sum from j≥k_q is constant, even if the individual constant is very large. The remaining (low) score is an integer between 0 and k_q−1.

Keep the count in each piece and all the low-score sums. For a mass column use the indicator of its piece and its s low scores. The target sum is an integer combination of these columns with nonnegative multiplicities. In a smallest-support combination of t distinct old masses, with t_i in piece i, the subset-pigeonhole argument gives
    2^t ≤ ∏_i(t_i+1) · ∏_q(t(k_q−1)+1).
Otherwise two subsets have identical count-and-score receipts; difference them, and transfer copies in opposite directions until a support column vanishes. Since the number of coordinates is O(s) and k_q−1≤log₂ L, this gives the claimed span bound. Keeping the piece counts restores the whole high-score sum exactly. Sort the retained old masses: as they lie in the old endpoint interval, taking differences places the interior units legally and transfers only surplus to endpoints. Outside cuts and endpoint pins stay unchanged. If all q>L, every k_q=1 and each piece is constant; keep just one old mass per used piece.

## Exact lower bound when every prime is large

Choose any s distinct primes q_i>2s, let L=2s, and choose an integer B>2s+1. Index the primes by i=1,…,s. Impose
    a+2i ≡ q_i^(B−1)   (mod q_i^B),
    P−a−(2i−2) ≡ q_i^B (mod q_i^(B+1)).
CRT applies separately to a and P−a, since the primes are distinct; adjust by full periods so a>0 and P−a>2s. For prime q_i, all steps except two have valuation increment zero. At z=a+2i−2 the increment is +B, and at z=a+2i−1 it is −(B−1), by the identity
    v_q binom(P,z+1)−v_q binom(P,z) = v_q(P−z)−v_q(z+1).
No other step hits either relevant residue because q_i>L. Relative to the value at mass a, the i-th score is 0 before mass a+2i−1, B at that mass, and 1 at every later mass.

Use a path of 2s+1 edges with endpoint pins a and P−a−2s, and no interior pins. Placing one of the 2s free units at each interior vertex yields the sorted mass list a,a+1,…,a+2s. Any replacement has length 2s+1 and no masses outside this interval. Its i-th normalized total gives both the number of copies of the peak a+2i−1 and the number of later masses: the latter count is ≤2s+1<B, so these two counts are determined as quotient and remainder after division by B. Hence all odd-offset multiplicities and all suffix counts are fixed, which also fixes every even-offset multiplicity (including 0 by total length). Every mass must occur once. Thus the 2s+1 bound is attained even when the replacement may use any allowed masses, not only previously used ones.

Examples checked with the exact factorial-floor formula: q=5, a=123, P=748 gives relative scores (0,4,1). For q=5,7 and a=6487498, P=20115878123, the relative profile is (0,0),(6,0),(1,0),(1,6),(1,1), so its five-mass witness cannot compress. These are exact joint readings of an unweighted pinned path; they neither solve the general wired valuation search nor identify a VOA operation.
