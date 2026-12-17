# Arbitrary faulty reports: exact adaptive weighted CRT price

Follow-up to [the one-fault split-torus theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c853000255fdf98e493784dfa28943152313898b/research/chebotarev-psl2-exact-adaptive-one-fault-weighted-bank.md). In its full stated scope, for any integer t≥0 the exact adaptive cost with up to t wrong whole reports and b flagged erasures is

    (t+1) S + t max_i (w_i − Σ_{j>i} w_j) + b max_i w_i,

where the positive coordinate prices are sorted descending and S=Σw_i. The fixed cost is (2t+b+1)S. With a single coordinate the two formulas agree. When the tag is the only live feature or when the pure odd prime-power case uses the nonsplit normalizer, the price is (2t+b+1) times the cheapest informative degree.

## Prime-independent proof (first ignore erasures)

For an independent product of alphabets, begin each coordinate with remaining global error bound r. Read it until one value occurs r+1 times. It must be truthful; all j dissenting reports are now known errors. This coordinate costs r+1+j reads, and the remaining bound becomes r−j. If j_i errors are spent at coordinate i, summing costs over the list gives

    (t+1)S + Σ_i j_i (w_i − Σ_{j>i}w_j),   Σ_i j_i ≤ t.

Descending order minimizes the maximum deficit: an adjacent inversion a<b with tail R contributes maximum b−R before the swap, versus max(b−a−R,a−R) after it. Thus the rule attains the stated bound for arbitrary alphabets and error values.

For a lower bound restrict each coordinate to a bit. On an all-zero truthful transcript every bit must be queried t+1 times: otherwise its singleton flip remains possible with at most t wrong reports. Order the coordinates by when that threshold is reached. At the (t+1)th query of a chosen bit i, answer 1 and continue answering 1 on that bit until giving t ones in total, with all other reports zero. Then answer zero. Until there have been 2t+1 queries of i, both all-zero and the singleton flip are consistent (this uses t≥1; t=0 is immediate). Every earlier coordinate has already cost at least t+1 reads, and every later coordinate must be read at least once in total on the modified path: if untouched, flipping it is consistent with the same errors as the all-zero input. This forces (t+1)S+t(w_i−tail), independently of interleaving. Maximize over i and minimize over threshold orders. In particular the worst case can be forced by concentrating the whole fault allowance on one coordinate.

For split-torus coset actions, the same hard product and simulation apply word for word: reading bits separately costs no more than the original action, and a simulated report can be wrong only if at least one of its own physical bit reads was wrong. In the upper bound, identical full reports at a single observer count as identical values; dissenting reports are certified errors. These facts transfer the exact cost, not just the strategy, to general transitive actions in the cited scope. In the one informative coordinate case a binary witness gives the usual 2t+b+1 bound.

## Why the erasure price adds exactly

Ignore flags while running the algorithm and retry the same coordinate, at cost at most b max w. For the lower bound fix one heaviest coordinate and have the adversary erase its first b attempted reads, on every branch. Construct the all-zero baseline and the threshold order using only nonerased reads. When deviating at any chosen bit’s threshold, use the t-lie adversary above while preserving the same erasure rule. The heaviest coordinate needs at least one nonerased answer on every resulting transcript, otherwise its value is unresolved (if it is the attacked coordinate, it needs 2t+1). Thus all b erasures are paid even if the attack switches the schedule before any heaviest-coordinate read. The lower bound on the nonerased portion remains unchanged. In the coset simulation, flag the entire simulated report if any constituent bit read was erased. This consumes at most one whole-report erasure for each bit erasure, and any remaining corrupted whole report still needs at least one constituent wrong bit.

Examples (without erasures): p=109 with repeatable marked inertia costs 15070 for two errors rather than 15950. At p=1471 with mark 7, four errors cost 128064 rather than 198720. Independent exact minimax replay on binary products yielded 137 for weights (2,27) with two errors; 51 for (3,5,7) with two; 55 for (2,3,5,7) with two; 173 for (2,3,7,23) with three; 83 for (2,9) with four. The recurrence keeps one bitmask B_j per exact discrepancy count j; response mask M replaces it by (B_j ∩ M) ∪ (B_{j−1} ∖ M). This does not address the realization of local subgroup pairs or the analytic Chebotarev bound.
