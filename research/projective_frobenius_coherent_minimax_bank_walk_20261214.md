# Coherent Frobenius banks with sharp edit budgets

The [endpoint decoder](https://github.com/eliottcassidy2000/math/blob/6fc17749a2414d4a048d4a369590ae7f9205fc0c/research/projective_frobenius_residue_endpoint_witness_backtracking_20261214.md) returns one witness at a time. For a complete stock we can choose all witnesses in one fixed frame so that **every initial segment simultaneously minimizes the worst change in actual points**.

## Bounded-stock minimax theorem

Take disjoint named blocks of weights h·w_i with ascending positive integral w_i. Suppose w_i≤1+sum of earlier w_j, including w_1=1. Let S(L) be total physical weight of blocks of size at most L. A bank at size k h must be a union of named blocks. Measure its distance from another by symmetric difference of physical points.

For target T>0 a multiple of h, let L be the least available physical block size with S(L)≥T. Any tour from empty through successive sizes h,2h,…,T has a step of cost at least 2L−h. Indeed the bank at T must contain a block of size at least L; when first used, that step adds at least L and removes at least L−h.

To attain the bound for every T with one tour, proceed recursively in nondecreasing size, even among equal-sized blocks. Suppose the previous tour has total capacity S and the next named block has size W; the completeness hypothesis says S≥W−h. Follow the previous tour from empty to its full bank, then add the new block and reset to the earlier state of size S−W+h. Resume the previous tour from that state, now with the new block adjoined. The reset adds exactly W and removes exactly W−h because it leaves the full previous bank. The new walk agrees with the old one through S and has maximum cost at most 2W−h. At each prefix target the last size reached by this recursion is exactly L, proving the sharp simultaneous assertion. In fact the very first use of each larger denomination occurs as late as physically possible.

This is a direct random-access selector too. Fix an ordering within each denomination W. For a current target x, with capacity S from strictly smaller denominations, use the first max(0,ceil((x−S)/W)) blocks of size W, subtract their mass, and continue downward. The recursion above proves this formula, and it avoids listing atoms or prior states. Once blocks are named, reading their chosen counts determines the physical bank without a new choice. The supplied replay compares prefix optima against an independent brute-force layered minimax DP.

## Frobenius application

For F_(q^(p^a))/F_q without the rational fixed points, cycle lengths are p,p²,…,p^a. Before the first p^j cycle the smaller stock has mass q^(p^(j−1))−q. This is at least p^j−p: put x=p^(j−1)≥p for j≥2, and use q^x−q≥2^x−2≥x(x−1)≥p(x−1). The middle inequality follows from x=2 and induction, using 2^x≥2x. Thus use h=p. With q=2 and degree 8, the capacities before the new sizes 4 and 8 are 2 and 14. At 2→4 the minimum unavoidable change is 6 points; by 14→16 it rises to 14. Merely reading the increment of two misses both carry costs.

For arbitrary extension degree, the same theorem applies *inside* any of the complete prime stocks from the [archive's residue-interval decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/5b53a8902eba8f30857d122e63784d1202895d67/cards/marked-ray-escape/frobenius-largest-prime-stock-exact-all-degrees.md), while keeping the particular smaller-prime witness fixed. The sharp lower bound there is for walks with those fixed outside choices, not for an entire residue interval that may allow exchanges between different stocks.
