# A larger complete-layered branch alphabet at the same exact limit

The [shared-origin layered construction](https://github.com/eliottcassidy2000/math/blob/421f2049875a1f57a2a2f2b1f987bd1530ab10c8/research/gilbreath-complete-layered-shared-origin-near-linear-storage.md) allows complete branching with m_j=floor(log j/(log log j)^3). The same wheel bank supports the larger alphabet

    m_j = floor(c log j / log log j)

for a sufficiently small constant c>0 depending on the fixed width and the construction. The fixed mask schedule, exact normalized limit L, and common omissions are unchanged. It gives

    U_N = O(N log N / log log N),
    log(number of N-block prefixes)
      = N(log log N − log log log N + log c) + o(N).

The closest point is that the padding window need not have subexponential size. It only needs to grow at a strictly smaller exponential rate than 2^j, while its upper and lower endpoints leave positive room above the doubling inequality.

## Proof

Use exactly the endpoint sets, progression of central gaps, spacing divisibilities, initial transition and fixed wheel exclusions of the linked construction. The total number of distinct addresses through block j is at most C_b(j m_j + m_j³ + j), because unchanged spacing compresses a block to O_b(m_j) addresses while all spacing changes together cost O_b(m_j³). For large j this is at most A_b c j log j / log log j, with A_b independent of c in (0,1]. Use a nondecreasing prime ceiling of this order. At most D_j=O_b(m_j²+1) forbidden progression classes occur per prime. The bound s_j=O_b(c j/log log j) for the number of primes follows from π(x)=O(x/log x), and log(D_j+1)=O_b(log log j). Both constants are independent of c; the starting index is allowed to depend on c.

Consequently the elementary inclusion-exclusion interval length 2(D_j+1)^(2s_j) has logarithm at most C_b' c j for all sufficiently large j. Passing from progression indices to marks multiplies span only by the fixed step 3K. Also log δ_j=O_b,K(m_(j+1)^2 log(2m_(j+1)))=o(j), so the perturbations of a central mark are subexponential even at spacing changes. Choose c small enough that C_b' c < log(2)/4 and now take H_j=exp(j log(2)/2). Both the search interval and every perturbation are o(H_j).

For all sufficiently large j, choose each central mark so the actual marks lie in the tube [L·2^j−(5/4)H_j, L·2^j−H_j]. This is possible since the central search and all perturbations fit in its interior. The lower end exceeds twice the previous upper end because (5/4)H_j < 2H_(j−1), using H_j/H_(j−1)=√2. The same strict first hit therefore holds simultaneously for every consecutive choice of colors. The normalized limit remains exactly L, since H_j/2^j tends to zero. Take the initial prefix and its transition as in the linked construction, with limit below L; passing into the new tube costs no further asymptotic constraint.

A tape is still recovered from its endpoint vector and vice versa. Thus the number of prefixes is the product of the m_j after the common beginning. Since log m_j = log log j − log log log j + log c + o(1), the displayed entropy follows by summation: the o(1) terms contribute o(N), and each of the two slowly varying logarithms has mean equal to its terminal value plus o(1) (split at N/(log N)^2). This argument concerns synthetic wheel-admissible tapes, not consecutive primes or the Gilbreath prime wall.
