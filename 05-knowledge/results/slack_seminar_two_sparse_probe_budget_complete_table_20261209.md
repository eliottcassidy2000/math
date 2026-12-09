# Complete two-sparse probe budget for every finite field, rank, and distance

A two-sparse row over \(\mathbb F_q\) reads at most two of \(r\) hidden coordinates. Write \(n(q,r,D)\) for the minimum length with Hamming distance at least \(D\). The seminar's constructions and finite-field refinements give a complete table. For \(D=1\), always \(n=r\). For \(D\ge2\):
- \(r=1\): \(D\). \(r=2\): \(D+\lceil D/q\rceil\).
- \(q=2\), \(r\ge3\): \(\lceil D(r+1)/2\rceil\).
- \(r=3\): the [all-field table](slack_seminar_rank_three_two_sparse_all_distance_table_20261209.md) applies. At \(q=3\) the budget is \(\max(D+2,\lceil5D/3\rceil)\), except \(D=3\) costs 6. At \(q=4\) it is \(\max(D+2,\lceil3D/2\rceil)\), plus one when \(D\ge4\) is even but not a multiple of six. For \(q\ge5\) there is no surcharge.
- \(r=4,q>2\): distance two costs 5. Distance three costs 7 for \(q=3,4\) and 6 otherwise. For \(D\ge4\), the cost is \(2D\), except that odd \(D\) over \(q=3\) costs \(2D+1\).
- \(r\ge5,q>2\): \(\max(r+D-1,\lceil rD/2\rceil)\), by the [cycle-bundle theorem](slack_seminar_nonbinary_two_sparse_probe_budget_all_distances_20261209.md), also obtained independently by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796860236861559?thread_ts=1796855245.499679).

## Rank two

There are \(q+1\) possible projective directions for a nonzero row. Each nonzero hidden vector misses exactly the rows in its unique orthogonal direction. Hence the optimum for length \(n\) has distance \(n-\lceil n/(q+1)\rceil\), by distributing rows as evenly as possible. Solving the inequality for \(D\) gives \(D+\lceil D/q\rceil\).

## Rank four

The cases \(D=2,3\) use respectively an unbalanced cycle plus a pin and [Euler's exact distance-three table](https://app.slack.com/archives/C0CR5PHT4LR/p1796860143810859?thread_ts=1796855245.499679).

If \(q\ge4\) and \(D=2k\ge4\), put \(k\) comparisons on each edge of a 4-cycle, split as evenly as possible between three gains. Proper supports cross at least \(2k\) rows. Full support detects at least \(4(k-\lceil k/3\rceil)\ge2k\). For \(D=2k+1\ge5\), give alternating edges \(k+1,k,k+1,k\) rows, again split among three gains. A proper support crossing just two light edges contains a heavy bundle, which detects at least one additional row. Full support detects at least \(2[(k+1-\lceil(k+1)/3\rceil)+(k-\lceil k/3\rceil)]\), which is at least \(2k+1\) for \(k\ge2\). These hit the incidence lower bound exactly, extending the field-four result to all higher distances.

At \(q=3\), [Euler's parity lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796860265902439?thread_ts=1796855245.499679) handles the remaining case. If \(n=2D\), the incidence bound forces no pins and degree \(D\) at all four vertices. On uniform full-support signs the mean detection count is exactly \(D\); to attain that distance it must be constant on the sign cube. The pair characters \(x_ix_j\) are independent, so every parallel bundle must be evenly split between its two gains. Thus every vertex degree is even. For the matching upper bound, a doubled 4-cycle with opposite gains gives distance four in eight rows, and doubled \(K_4\) gives distance six in twelve. Stack them to obtain every even \(D\ge4\). Delete one row from the latter for \(D=5\); stack the seven-row distance-three code with an even block for odd \(D\ge7\).

The table concerns Hamming distance for scalar-valued probe rows, not Euclidean noise or a stronger sparsity condition coupling the row supports across primes.
