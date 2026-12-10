# A graded corner shield cuts the Ferrers square-log budget to 3/8

The [triangular corner shield](shannon_ferrers_trimmed_spectrum_and_triangular_noise_shield_20261210.md) needs leading constant 1/2 in front of (α−1)^2(log_q n)^2 to obtain correlation n^(−α), α>1. A **graded**, partially filled triangle lowers this to **3/8**. A first-clean-pivot argument gives a lower bound of **1/4** for every predetermined erase set. The sharp global constant between them is not determined here.

For a fixed field q, write π=1−1/q and `Corr` for the correlation of the marked Ferrers correction before and after independently refreshing all entries in a chosen deterministic set. For α>1 let K_α(n) be the least number of entries needed for `Corr≤n^(−α)`. Then

    (1/4 + o(1))(α−1)^2(log_q n)^2 ≤ K_α(n)
        ≤ (3/8 + o(1))(α−1)^2(log_q n)^2.                   (1)

The designed noise is chosen before seeing the tile. Randomness below constructs a fixed set, not an adaptive refresh rule.

## The exact part of the spectral measure

Use the [cut rectangle spectrum](shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md) with the [exact star correction](shannon_ferrers_exact_star_correction_and_four_corner_influence_20261210.md). In the unnormalized spectral measure, for each pivot i independently choose kept rows ≤i and kept tail columns >i with Bernoulli(π) bits, require a nonempty tail set, and add the pivot column. Keep the associated upper rectangle. Every coefficient on a support involving at least two rows is exact. The one-row supports of length at least two cancel: for row r and edge columns T with |T|≥2, only pivots r and min T can produce that star, and their weights sum to q·q^(−n)(q−1)^|T|, precisely the star correction. The singleton weight is q^(−n)(q−1). The normalized correlation is surviving spectral mass divided by V_n=n+O_q(1). In particular, all singleton contributions together are O_q(n²q^(−n)) on the unnormalized scale. We can work on supports using at least two rows. This is why suppressing just one kept row is not the relevant coverage problem.

## Graded two-row and two-column shielding

Let L=(α−1)log_q n. Use a corner with row coordinates r≥1 and reversed column coordinates s≥1, identifying the position (r,n+1−s). In an initial construction independently occupy this corner at probabilities

    p_(r,s) = (1−(r+s)/W)_+,
    W = (3/2)(L+L^(4/5)) + O(1).

The expected size is W²/6+O(W)=(3/8+o(1))L². There is a deterministic realization of size at most that mean plus O(W^(3/2)) such that uniformly for each pair r_1<r_2≤W, its union of erased neighbors has size at least

    (2/3)W − r_2 − O(W^(3/4)+1).                           (2)

The same is true for all column pairs, with r_2 replaced by the larger reversed column coordinate. In fact two independent candidates with probabilities at least p have union probability at least 2p−p². Along the later row use p=(1−(r_2+s)/W)_+. The integral of 2p−p² across the full profile is 2W/3; omitting the first r_2 positions subtracts at most r_2, and the sum-to-integral error is O(1). Hoeffding with deviation W^(3/4) works simultaneously for O(W²) pairs (failure O(W² exp(−c√W))); the count of erased edges also concentrates within W^(3/2). This proves the existence of the stated realization.

Add an ordinary long matching with M=O(log n) edges, disjoint from the corner's first W rows and last W columns, using the next M rows and the previous M columns. Choose M so that n(1−π²)^M≤q^(−L−1). For every pivot between the two small endpoint windows, matching survival alone is at most (1−π²)^M. For a pivot in the left endpoint window, consider the two first kept rows r_1<r_2 (otherwise only the already accounted singleton can survive). The probability weight for the second row to be r_2 is at most O_q(r_2 q^(−r_2)), and the tail must avoid all the pair's erased corner columns. For r_2≤W, (2) bounds the resulting probability by a polynomial factor times q^(−2W/3+O(W^(3/4))); for r_2>W the row probability alone makes it smaller. For a pivot in the right endpoint window, use the two rightmost selected columns, including the forced pivot if it is one of the two. There are two because the tail is nonempty. If the second rightmost has reversed coordinate s_2, its upper-bound weight is O_q(s_2 q^(−s_2)): at most one forced column is involved, and all other earlier reversed columns except the first selected one are absent. The rows must then avoid their erased corner neighborhoods, so the transposed bound (2) applies. All these corner neighbors lie strictly before the right window. Ignoring matching in the endpoint windows only increases the bound. The O(W+M) endpoint pivots and the polynomial factors are absorbed by L^(4/5), which dominates the concentration error and log L. Including the singleton mass and dividing by V_n proves the upper bound in (1).

The linear grade is optimal **within the following integral shielding design**, not among all erase sets. Suppose a diagonal occupation profile p(t)∈[0,1] for t=(r+s)/L uses the conservative pair estimate 2p(t)−p(t)^2 for the later row, and imposes ∫(2p−p²)dt≥1. This condition gives every shifted lower bound in (2) because the integrand is ≤1. The cost is ∫ t p(t)dt. Write g=2p−p², so p=1−√(1−g). Its weighted convex integrand has derivative t/[2√(1−g)]. At the minimizer this derivative is a constant λ where g>0, and ≥λ at g=0. The integral-one solution is g(t)=[1−(2t/3)^2]_+; equivalently p(t)=(1−2t/3)_+. Integrating t p(t) gives 3/8. The derivative inequality integrated against any other feasible g proves optimality in this profile class.

## A universal lower bound by the first clean pivot

Let an arbitrary K-entry erase set have row neighborhoods N_r. For r<s with s+|N_r∪N_s|<n, choose the **first** pivot i≥s at which neither row has an erased entry in column i, ignoring the diagonal if i=s. Such an i exists with a free tail column after it: all skipped columns were in U=N_r∪N_s, and s+|U|<n leaves at least two available positions on or after s. Keep exactly rows r,s; suppress all erased tail columns in U, and keep any one free later column. The resulting nonempty spectral support avoids the erase set and involves both rows, regardless of whether the pivot equals s. Its unnormalized contribution is at least

    π³ q^(−i+2−|U ∩ {i+1,…,n}|) ≥ π³ q^(−s+2−|U|).

The gain in the last inequality is the point of the first clean pivot: every unit of pivot displacement spends one erased column that no longer has to be suppressed in the tail. No asymptotic gap for finding a legal pivot is charged. Consequently n·Corr≥c_q q^(−s−|U|) for these two rows.

For each pair (2j−1,2j), j=1,…,T, bound |U| by the sum of its two row degrees. The pairs are disjoint, so their summed degrees are at most K. Taking T=ceil √K in the range K=o(n) ensures the required free tail for each pair, and shows

    −log_q(n·Corr/c_q) ≤ K/T+T+1 ≤ 2√K+O(1).

If Corr≤n^(−α) this gives the lower bound in (1); K not o(n) already exceeds the scale of interest. It applies even to erase sets that spend their whole budget close to the diagonal rather than at the corners. Exact finite replay checked 3,087 two-row lower bounds and 123 star cancellations at q=2,3,5 through n=5.

The remaining gap is geometric: the lower bound only uses row degrees and discards overlap information. Proving a sharp constant would need constraints coupling left endpoint row-pair unions and right endpoint column-pair unions in the same bipartite erased graph. This is distinct from the finite three-edge and four-edge repairs at the single-log critical budget.
