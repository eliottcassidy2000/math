# Exact affine costs with several primes sharing one mixed-radix digit

[Hadamard's prime-power rail law](hadamard_mixed_radix_affine_gray_divisibility_exact_cost_20261211.md) prices the affine walk when each digit belongs to a single prime. For digits that combine primes, rail moves on the same physical coordinate count only once. If the exponents are nondecreasing along each prime's own occurrence order (in particular for **all squarefree radices**), the exact problem is a weighted matching of rail phases to physical digit axes. A linear combination involving several axes in the same primary component cannot improve the optimum.

Let G=∏_(i=1)^k Z/q_i, with the standard simultaneous-prefix carries c_j=e_1+...+e_j and multiplicities w_j. For each p list the physical slots I_p={i:p|q_i} in increasing order. At a time with carry c_j, p's current phase is its last occurrence i≤j in that list (p inactive if none). Choose, separately for each prime p, a permutation π_p of I_p among slots of equal p-exponent. Define

    C(π)=Σ_j w_j · |{ π_p(last occurrence of p by j) : p active by j }|.

Then the minimum total physical digit changes over all affine automorphisms is exactly min_π C(π). Permuting output labels does not change cost.

## Why one rail never needs multiple axes

Use the primary decomposition of G. For a chosen p, denote its component generators in occurrence order by h_1,...,h_t with orders p^(e_1)≤...≤p^(e_t). The phase vectors u_l=h_1+...+h_l are another generator basis of this same typed product: orders are p^(e_l), and the lower-triangular change admits the inverse h_l=u_l−u_(l−1). Let A_p be the p-primary part of any proposed automorphism. The columns A_p u_l form a basis after reduction modulo pG_p.

The determinant of this reduced matrix is nonzero, hence some permutation selects a nonzero entry in each column with distinct row. The row of such an entry cannot have exponent larger than the exponent of its column's phase: an element of order at most p^(e_l) has coordinates divisible by p in all cyclic factors of strictly larger exponent. Thus the selected row exponents are ≤ the corresponding column exponents. Their total exponent sums are equal, so every selected comparison is equality.

Replace A_p by the automorphism sending u_l to the unit generator of its selected row. This preserves the exact exponent type. Moreover its support is contained in that of the original image for every phase. Do this for each prime. In the full mixed product, a digit changes iff at least one of its primary coordinates changes. Hence shrinking all primary phase supports cannot increase any physical carry weight. Conversely each such matching is attained by the corresponding primary basis permutations. This proves the formula and shows why adding separate prime charges would overcount whenever their selected axes meet.

## Small mixed example

For q=(2,3,6), carry counts are 18,12,6. Each prime has two phase axes and their only common physical axis is slot 3. If both primes use it on carry 2, they cannot use it on carry 3, giving cost 18+12+12=42. Aligning both on carry 3 instead costs 18+24+6=48; if neither aligns the cost is 54. Thus the exact minimum is 42, between the Gray ideal 36 and the separate-rail charge 54. The middle-vs-final alignment is dictated by the carry weights, not by the group orders alone.

If a prime's exponents decrease along its rail, the prefix phases do not form a generator basis with the original exponent types. The matching reduction is not asserted there; the more general module optimization is a separate problem.
