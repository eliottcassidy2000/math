# Mean regular-tournament defects almost reconstruct the entire clock

This is a different observer from [the full unrestricted defect histogram](https://github.com/eliottcassidy2000/math/commit/0c2c756ca49d54665f51e044ef97db2395eeaedb). Choose a uniformly random labeled regular tournament on a known odd number n≥3 of vertices. For a permutation P let F_d=|Fix(P^d)|, and let D_d count the unordered pairs whose orientation differs from its image under P^d. Then

    E[D_d] = binom(n,2)/2 + n/(4(n−2)) · [ F_(2d) − (F_d−1)^2 − 1 ].

**All power means determine the cycle list, with exactly one ambiguity:** three fixed vertices can replace a 3-cycle if every other cycle length is divisible by 3. Conversely every such exchange preserves all means. In particular genuinely moving clocks (no fixed vertices), even if they contain even cycles, are determined by the means.

## Why the mean is a two-tick formula

Write B_ij=+1 if i beats j and −1 otherwise. Relabeling invariance makes all one-arc means zero. For four distinct vertices the expectation of B_ij B_kl is zero by swapping k,l. For distinct i,j,k, regularity gives Σ_(j≠i) B_ij=0, so squaring and using symmetry gives E[B_ij B_ik]=−1/(n−2). With head-to-tail ordering the sign is +1/(n−2).

Now put f=F_d, and t=(F_(2d)−f)/2, the number of transpositions of P^d. Unordered pairs fixed pointwise (binom(f,2) of them) contribute zero defect; the t transposition pairs contribute one. There are f(n−f) pairs with a single fixed endpoint; their common-end correlation is −1/(n−2). There are n−f−2t pairs made of consecutive sites in a cycle of length at least three; their head-to-tail correlation is +1/(n−2). All remaining pairs have disjoint image and correlation zero. Summing (1−correlation)/2 and substituting t yields the formula.

## Why only the three-cycle ambiguity survives

Let F_d and G_d be the fixed counts of two clocks with equal means at every positive d, and let Δ_d=G_d−F_d. Equality of means gives the recurrence

    Δ_(2d) = (F_d+G_d−2) Δ_d.

If Δ_d≠0, then F_d+G_d≤3. Indeed if their sum were ≥4, the sum could only increase along successive doublings (fixed sets are nested); the magnitude of the difference would keep at least doubling, impossible on n sites.

First suppose F_1=G_1. If F_2≠G_2 their only allowable pair is (0,2) up to order, since they have the same parity; the recurrence forces F_4=G_4. But a difference of ±2 from the transpositions cannot be canceled by a multiple of 4. Thus the 2-cycle counts are the same. Any difference from 3-cycles contributes 0 or ±3 sites at multiples of 3, since a nonzero difference at d=3 has total ≤3. If some length m≥4 differs, choose the least such m. At d=m the new term is a nonzero multiple of m, which cannot cancel the possible ±3 from length 3; yet one count is at least m, a contradiction. Thus all larger cycles agree, and equal total n forces the 3-cycle counts to agree too.

Now suppose F_1<G_1. The possible pairs are (0,1), (0,2), (1,2), (0,3). In the first three cases, take the smallest nontrivial odd length m present on either side, if any. At d=m the difference is Δ_1 plus a multiple of m; it is nonzero, and the sum is at least m+F_1+G_1>3, impossible. So there are no nontrivial odd cycles. With odd n each clock would then have an odd number of fixed sites, excluding all three pairs.

It remains to consider (F_1,G_1)=(0,3). If a length m≥2 not divisible by 3 occurred, take the least such length on either side. At d=m the difference would be 3 plus a multiple of m (nonzero), with total at least m+3, impossible. All nontrivial lengths are therefore multiples of 3. At the least nontrivial length m, equality of counts is forced by the sum ≥m+3. The new difference 3 plus a multiple of m can vanish only at m=3, with one more 3-cycle on the F-side. Both counts are now ≥3 for every d divisible by 3, so must be equal there. Divisor subtraction recovers all other multiplicities. For d not divisible by 3, the exceptional pair stays (0,3) at d and 2d; substitution shows the same mean.

As a concrete 27-site example, nine 3-cycles and eight 3-cycles plus three fixed sites have identical mean signatures. This is a mean-only collision; it is not a claim about the entire **regular** defect histogram. The two-tick result needs known n and a uniform measure on regular tournaments, not a fixed auxiliary tournament.

Archive routes: the untagged histogram's doubling chains; the two-length regular padding law (a fixed vertex is not always passive); and tournament row-moment recovery (the signed row relation creates a nontrivial common-end covariance).
