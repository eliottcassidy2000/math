# The exact runner-up reciprocal area has a one-site hole pair

The [sharp quintic bound](https://github.com/eliottcassidy2000/math/blob/4269ad9d16d7e90c52849932bc72af0e0baee3e0/research/euler-staircase-reciprocal-simplex-strength-and-budget.md) gives the unique maximizing five-name layout AIAIA, with unscaled augmented determinant 32/9 in absolute value. The exact second-largest absolute determinant is **64/25**, attained only (up to translation and reflection) at active names (0,2,6), inactive names (1,5). Thus deleting the alternating maximizer drops the squared coefficient to at most **(18/25)²=324/625** of its peak.

Proof. Use unscaled entries 1/(a−j) and an initial all-ones column. Call an inactive name flanked when both its neighboring even sites are among the three active names. If neither inactive name is flanked, each column has range at most 4/3 and the rectangle area bound gives a determinant of at most 16/9. If both are flanked, the layout is the known maximum. Otherwise by translation and reflection the flanked name is 1 with neighbors 0,2, and the third active name is an even a≥4. Set u=1/(a−1). For the other inactive name k put v_i=1/(i−k). The augmented determinant expands exactly to

    D = 2v_a − (1−u)v_0 − (1+u)v_2.

If k is not a neighbor of a, then |v_a|≤1/3. Of |v_0| and |v_2| at most one can be 1, because the only common neighbor is already used. The other is ≤1/3, so |D|≤2+(2/3)u≤20/9. If k=a+1 then v_a=−1 and the two remaining terms are positive with sum less than 2, yielding |D|<2. The only remaining case is k=a−1. Here a≥6, since a=4 would make k flanked too. Then

    D = 2 + u(1−u) + (1+u)/(a−3).

Both added terms strictly decrease with a≥6, using 0<u≤1/5. At a=6 this is 64/25. This proves the runner-up and its equality case.

The bound is on one quintic coefficient, not a five- or six-query TV upper bound. It can restrict which completions receive a large five-point term, while the existing joint tail describes how mass at a fixed active support is distributed far away.
