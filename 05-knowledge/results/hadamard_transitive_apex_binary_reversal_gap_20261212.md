# Exact opposite-mask gap on a transitive spine

Specialize the [cut-and-charge reader](hadamard_marked_apex_cut_charge_contact_degree_20261212.md) to the transitive spine 1→2→…→n. Hold the spine fixed and complement **all** apex contacts.

The ordered two-path cover C_ij ending at i and restarting at j is 1 for j=i+1, 2^(i−j−1) for i>j, and zero otherwise. In the second case each vertex strictly between j and i independently goes on either side, and other placements are forced. The only path of the spine starts at 1 and ends at n. Substituting row and column sums in the charge gives, for n≥2,

    2l(B)=rev_n(p)−p+b_1−b_n,   p=Σ_i b_i 2^(i−1).

Put m=floor(n/2) and s_i=b_i−b_(n+1−i). The numerator has signed weights w_i=2^(n−i)−2^(i−1)+[i=1] for i=1,…,m. Each exceeds the sum of the weights interior to it: before the correction the excess at i is 2^(n−m)+2^m−3·2^(i−1), positive and minimized at m. Therefore the outermost unequal pair fixes the sign; neutral words are exactly the palindromes. For n≥4, the smallest nonzero |l| is attained by breaking only the innermost pair. It is 2^(m−2) for n=2m, and 3·2^(m−2) for n=2m+1. At n=2 and 3 the values are respectively 1 and 2. The difference between opposite-mask counts is 2|l|.

**Classification:** a gap of two exists only at n=2 and n=4. At n=2 the pair is 1/3. At n=4 the unequal inner pair and matched outer pair are mandatory. One mask of each complementary pair is a singleton at a middle vertex, whose integer cut degree is 3. The center is 4 and the physical pair is 3/5. Exact mask replay through n=9 gives minimum half-gaps 1,2,1,3,2,6,4,12 as predicted. This is for complementary contacts, not separate masks or arbitrary physical extensions.

The binary timing here is not a Collatz descent statement. It names exactly which comparisons carry the charge: a reflected pair of digits still unmatched at the outermost differing positions cannot be canceled by the deeper ones. So increasing a transitive spine cannot retain a unit charge; change the core or stop using opposite masks.
