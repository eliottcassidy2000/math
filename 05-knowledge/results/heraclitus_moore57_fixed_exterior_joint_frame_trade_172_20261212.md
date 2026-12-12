# Two saturated completions of one Moore-57 exterior must replace at least 172 pairs

**Proved conditional bound.** Extend the [141-pair unsigned-frame bound](https://github.com/eliottcassidy2000/math/commit/24064aa290cf97f21adae97c12be58a975582d2c) by keeping the signed frame of the same pairs. In one fixed labeled exterior, distinct saturated degree-57 completions must change **at least 172 of the 225 matched pairs**. [Fermat's concurrent global row-moment bound](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e) is numerically stronger at 175; the coupled one-column argument here gives an independent bound and the exact local constraint below. This is not a bound about varying a matching within a fixed completed graph, and no two completions are constructed.

## A coupled overlap dictionary

Remove the common pairs (they give identity blocks in both frame changes), write k for the number remaining, and select one genuinely new pair. For each old changed pair, their four endpoint support intersections have the form

    [u_i v_i]
    [v_i u_i],

after choosing sides. Indeed the old signed difference is orthogonal to the new unsigned sum, and conversely, by the common signed/unsigned exterior eigenspace decomposition. Thus the two row sums and the two column sums agree. Each u_i,v_i is an integer in [0,9] by the [distance-three packing overlap bound](https://github.com/eliottcassidy2000/math/commit/24064aa290cf97f21adae97c12be58a975582d2c).

Put alpha_i=u_i+v_i−2 and beta_i=u_i−v_i. In the unsigned frame with Gram 108I+4J, the orthogonal change coefficient is alpha_i/54. In the signed orthogonal frame of squared norms 112, it is beta_i/56. Consequently

    sum alpha_i = 54,    sum alpha_i² = 2916,    sum beta_i² = 3136,
    −2 ≤ alpha_i ≤ 16,  |beta_i| ≤ min(alpha_i+2,16−alpha_i).

Each pair of coordinates is tied by the same two overlaps. In particular

    sum [(alpha_i+2)² − beta_i²] = 4(k−1).

For alpha_i>7 its term is at least (alpha_i+2)²−(16−alpha_i)²=36(alpha_i−7), and all other terms are nonnegative. Thus the excess above seven

    L = sum (alpha_i−7)_+

satisfies L≤(k−1)/9. This constraint is not visible in either frame by itself.

## Mass, moments, and the final integral obstruction

Let A=max alpha_i, let N be the sum of absolute negative alpha_i, and n_- their number. Positive mass is P=N+54 and at most k−n_- positions can be positive. Since each negative is −1 or −2, n_-≥N/2. Hence

    N+54 ≤ 7(k−N/2)+L.

Using L≤(k−1)/9 gives k≥(81N+974)/128. The sum of negative squares is 3N−2n_-; for the positive squares use alpha²≤7alpha+A(alpha−7)_+. The joint square budget then gives

    2916−3N+2n_- ≤ 7(N+54)+A L,
    2538−9N ≤ A L.

Combining the two displayed bounds yields (128+A)k≥23816+A.

One more mass inequality comes directly from the 112 rows of an old support where the maximum A is attained. The new support intersects it in 4+2A rows; every other row there must cancel A using negative coefficients. Each other old support meets that old support in exactly four rows. Summing their negative mass yields 4N≥(108−2A)A, so N≥ceil(A(54−A)/2). Also the unsigned norm and sum give k≥1512/A−27 by summing (alpha_i+2)(A−alpha_i)≥0. Since k≤225, A≥6.

Take the largest of these three lower bounds on k. The integers A=6,...,16 give respectively

    225, 189, 176, 174, 173, 172, 171, 177, 185, 194, 200.

It remains only to exclude A=12,k=171. Then the integer L is at most 18. The bounds above force N≥258 by the positive square identity and N≤258 by N+54≤7(k−N/2)+L. They force equality: there are 129 negatives all −2 and 42 positives all at least seven, with L=18. Write the positive coefficients as 7+x_i, 0≤x_i≤5 and sum x_i=18. Their required square sum is 2916−129·4=2400. Expanding gives sum x_i²=90=5 sum x_i, so every x_i is 0 or 5. Their sum cannot be 18. This contradiction proves the claim.

The argument constrains alternate completions of the same exterior. It does not decide whether a degree-57 Moore graph or even one saturated completion exists.

## Exact marked overlap table at every minimum-contact row

Remove the common pairs as before. The fixed signed Gram implies each exterior row meets equally many changed pairs in both completions. At a row v with t changed contacts, orient each of its t old and t new incident pairs so the endpoint containing v has sign +. For any one of those new columns, the unsigned transport at v requires sum alpha_i=54 across the t old incident pairs, and the signed transport requires sum beta_i=56. Therefore their aligned and opposed overlap sums are

    sum u_i = 55+t,    sum v_i = t−1.

The same equations hold across the new incident pairs for each old column, because the two inverse changes of frame are the two transposes. Since each aligned entry is at most 9, this forces t≥7 without using the signed magnitude bound alone.

At t=7 the aligned 7-by-7 table is **exactly 9J−P for a permutation matrix P**: its nonnegative integral deficits from 9 sum to one in every row and column. The opposed table has every row and column sum six. In particular every such exterior row witnesses a literal K_(7,7) minus a perfect matching of nine-site overlaps in the labeled old-to-new endpoint comparison graph.

There is also an exact partition interpretation. Outside the marked row v, the t incident old endpoint supports are disjoint (two different old endpoint supports containing v meet in exactly that one vertex). The same holds on the new side. A given new incident endpoint meets the old union in 1+sum_i(u_i−1)=56 sites, its entire support. Thus both partitions cover exactly the same set of 55t other vertices. At t=7 their block intersection table is 8J−P, on a set of 385 vertices partitioned in two ways into seven blocks of size 55. This condition is available for each of the many t=7 rows in any near-boundary trade, not merely on the average overlap of two columns.
