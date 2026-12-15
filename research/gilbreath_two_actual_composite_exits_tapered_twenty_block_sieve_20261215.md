# Tapered sieve blocks cut the two-actual-composite-exits budget

The [seventeen-block two-exit construction](https://github.com/eliottcassidy2000/math/blob/c0551c870b3ceaae75785afd27e797826bd75920/research/gilbreath_partitioned_sieve_two_actual_composite_exits_20261215.md) marks ordered pairs of distinct blocks with six odd primes. The [logarithmic-height version](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md) protects actual prime adjacencies in a window proportional to log X. Its squarefree base-modulus restriction is retained here. The improvement is purely the allocation of fine bins to coarse blocks, not a stronger prime sieve.

**Result.** For fixed r≥2, fixed even squarefree Q₀ and a prescribed unit class modulo Q₀, the logarithmic-height two-exit theorem holds with m=45(r−1)+1 in [Banks–Freiberg–Maynard, Theorem 4.3(i)](https://arxiv.org/pdf/1404.5094#page=10) and the same **six** auxiliary marking primes. This replaces the sufficient m=255r+34 of the original allocation. One takes all 20 labels consisting of a three-element subset of the six marks, not just 17 of them. For every sufficiently large X this gives an actual consecutive-prime core of length at least r and both collars above c log X, with both forced zero-completion candidates composite. The constants still depend on the fixed parameters; no growing-r estimate follows.

## Exact occupancy optimization with an even number of blocks

Write R=r−1, and let the 2l ordered coarse blocks have fine-bin capacities c₁,…,c_(2l), each at least R. The sieve guarantees at least m+1 occupied fine bins out of 8m+1. If there is no interior occupied coarse block with at least r occupied fine bins, and the extreme occupied blocks are i<j, the total is at most

    c_i+c_j+(j−i−1)R.

This bound is attained by putting the full capacities in the endpoints, R in every block strictly between them, and zero outside. A single occupied block is also covered by a two-endpoint upper bound (all capacities are positive). Thus the exact occupancy requirement is that the displayed expression is at most m for every i<j.

Pairing i with 2l+1−i, for 1≤i≤l, gives the capacity upper bound

    sum c_i ≤ l m − l(l−1)R.

When capacities of at least R are possible, this bound is attained at the parameters below by two linear ramps. Let a=floor((m+R)/2), b=ceil((m+R)/2). Use

    c_i = a−R(l−i)           for 1≤i≤l,
    c_j = b−R(j−l)           for l<j≤2l.

Across the midpoint the two-ramp constraint is exactly m, and for two left endpoints it is at most 2a−R≤m. For two right endpoints it is at most 2b−3R≤m, since R≥1. The sum is l m−l(l−1)R. For l>8, the budget 8m+1 therefore requires

    m ≥ ceil((l(l−1)R+1)/(l−8)).

For l=10, the threshold is m=45R+1. Both ramps then stay above R, and their sum is 8m+2; reduce the last block by one fine bin. This verifies feasibility at the integer threshold and sharpness **within the twenty-block occupancy scheme with capacities at least R**. For l=9 the corresponding construction gives m=72R+1: there is no need to use a balanced partition even if one wants only 18 labels. Checked all 190 endpoint pairs for R=1,…,1000 in the 20-block construction.

## Actual primes and the scope of the saving

Use the same universal marking as in the earlier paper: for block S use residue 2 at marking primes in S and 1 at the rest. If S≠T then T∖S is nonempty, so reflecting a prime from T about a core class from S hits zero at one of the marks. All 20 such labels are permitted with the same squarefree modulus. Each fine bin still contains the same number of candidate forms, as required in Theorem 4.3(i); it is only the count of fine bins assigned to each coarse block that changes. Choose the fixed permitted tuple size from that theorem using the new m.

Fit twenty disjoint coarse intervals inside the upper part of the logarithmic guard window in the cited construction, taking its small constants for twenty instead of seventeen. The prime number theorem in the fixed mark classes supplies the requisite finite numbers of candidate offsets in each interval. The smooth-difference and squarefree pre-sieving checks depend on their being in the same allowed window, not on equal coarse occupancy. The tapered count supplies a core block strictly between occupied blocks on the left and right; guarding noncandidate offsets makes the facing primes its actual neighbors. As in the existing logarithmic proof, their half-gaps dominate the whole ordered interior toll and both forced candidates are composite by reflection. This is a smaller fixed sieve parameter for *actual* guarded panels, not a prevalence theorem, a Cramér-scale prime-gap bound, or a transfer to the wall.
