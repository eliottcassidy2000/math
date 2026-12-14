# Count every inverse fold branch in an alternating-drift frame

2026-12-14. Extend [Euler's one-reflection core](https://github.com/eliottcassidy2000/abstract-structures/blob/dbc167ad5e9473f0df9570b84ac37e4b768e378a/cards/marked-ray-escape/gilbreath-inverse-reflection-core.md) and the [arithmetic-band count](gilbreath_narrow_band_inverse_folds_sharp_quadratic_20261214.md). The same signed return coordinate gives an exact inverse count even when several branches stay alive. In a narrow band, the count grows linearly in the number of folds times the **observed alternating drift span**, not the largest possible drift accumulated over that many folds.

## Exact finite active state

Use centers a_1,...,a_d in inverse order, all nonnegative integers, and put M=max a_j (set M=0 for the empty word). A candidate x>M has only the predecessor a_j+x on every subsequent fold. It stays above M. So store its multiplicity but not its location. Call the candidates in [0,M] active; start from the single target v.

Let q_0=0 and q_j=a_1−a_2+...+(−1)^(j−1)a_j. At stage j write each active candidate as x_j=(−1)^j(u_j−q_j). At step j:

- an inverse reflection a_j−x sends u to itself;
- an inverse addition a_j+x sends u to 2q_(j−1)−u;
- keep either candidate precisely when its new coordinate is in the active window J_j=q_j+(−1)^j[0,M].

Thus with V_0={v} for v≤M, the active set obeys the exact transport

    V_j = (V_(j−1) union (2q_(j−1) − V_(j−1))) intersect J_j.

A reflection not in J_j is invalid, not an exit: a_j−x≤M, and the only other possibility is negative. For each u in V_(j−1), count one exit if a_j+(−1)^(j−1)(u−q_(j−1))>M. This branch stays above the cap forever. No different candidates merge when inverted: a new value maps to exactly one previous value under its fold. Zero is handled by taking a set, since its two sign choices agree. The exact final nonnegative count is the cumulative exits plus |V_d|. For the positive count subtract one precisely when q_d is in V_d. When v>M the count is one throughout.

## Uniform drift bound independent of absolute center size

An addition can remain active only if x≤M−a_j. Its u-coordinate is therefore confined to the one-sided interval

    I_j = q_(j−1) + (−1)^j [0,M−a_j].

Reflections preserve u. Consequently every active candidate is either the original u=v or belongs to one of these intervals encountered so far. All u always have parity v modulo two. If U is the number of points of that parity in the union of the I_j, at most U+1 candidates are active at any time. Each active candidate creates at most one exit per fold, hence the full count is at most (d+1)(1+U). Computing the count by iterating the active sets uses O((d+1)(1+U)) dictionary operations and O(1+U) stored states rather than enumerating all large preimages.

For centers in [A,A+B], let D_e and D_o be the spans of the even and odd q_j among j=0,...,d−1; omit an empty lane. The even-j-prefix intervals point left, the odd-j-prefix intervals right, each of length at most B. Hence

    U ≤ (1+floor((D_e+B)/2)) + (1+floor((D_o+B)/2))

with only the present lanes included. The directional drift on the face, not merely its inventory of centers, controls the size of the active register. This applies at a turn after choosing the actual facing boundary. It does not depend on the terminal target being away from either band endpoint.

## Balanced repetition and exact boundary examples

Repeating an even block with alternating sum zero keeps both q-spans bounded by the spans in one copy. Repeating **any odd block** has the same property after grouping two copies: the signs of the alternating sum reverse on the second copy. These families have a linear inverse bound uniform in the number of copies and in the common offset of the centers. The finite active-set map over one balanced period eventually repeats; the exact number of escapes per period follows an eventually periodic sequence, so the preimage count has a constant increment over some period thereafter. This is an exact finite-state statement, not just a linear estimate.

For A≥4, repeat (A,A+1,A+1,A) in inverse order m≥1 times. The nonnegative preimage counts are

| Target v | Count |
|---|---:|
| 0 | 1+3m |
| 1 | 1+5m |
| 2 through A−1 | 1+4m |
| A | 1+2m |
| ≥ A+1 | 1 |

To obtain these formulas, apply the four folds in the active window [0,A+1]. Targets 0,1,2,...,A−2,A return to themselves as the only active candidate and have respectively 3,5,4,...,4,2 escapes. The target A−1 returns to {A−1,A+1} and has three escapes; the helper A+1 escapes at the first step of the next block and is recreated by the main candidate. Targets ≥A+1 escape immediately. For target zero the positive count excludes the surviving zero. The alternating pair (A,A+1) instead drifts in its even lane; its [quadratic boundary example](gilbreath_narrow_band_inverse_folds_sharp_quadratic_20261214.md) shows that the dependence on drift cannot in general be omitted while taking the common offset large.

Exact finite replay: literal inverse sets and the active-coordinate count agree on 18,750 prefix/target tests with lengths through 15 and mixed centers 0,...,18. The displayed balanced formulas additionally agree on all 3,080 combinations of 4≤A≤25, 1≤m≤8 and 0≤v≤A+2.

## Use and limits

The whole-bill sieve can now price a reconstructed branch by its **actual** alternating spans, including words with no constant stretch. Bounded spans and bounded small-band widths give total inverse entropy O(d log d) over d extensions, without excluding any low target. This does not bound the alternating spans on most cheap actual-prime routes or locate the exceptional origins at the prime-3 wall.

Archive draws: the [polygon areal clock](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/05-knowledge/results/polygon_areal_transport_20261021/REPORT.md) motivates transporting the threshold together with its coordinate; [affine binomial phase separation](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/01-canon/theorems/THM-3253-fc-affine-binomial-cyclic-residue-exclusion.md) suggested keeping the two marked phases rather than summing them first; the [private square-sum relay](https://github.com/eliottcassidy2000/math/blob/8b06903523808c5177750dc68006e3d0054e98b7/research/square_sum_private_three_edge_relays_20261213.md) suggested counting exits only after certifying that they cannot reattach.
