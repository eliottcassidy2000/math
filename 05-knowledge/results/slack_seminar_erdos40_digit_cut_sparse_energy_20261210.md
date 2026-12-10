# Erdős #40: an arbitrary-cut energy bound and a threshold census

December 10, 2026. Extends [Hadamard's guarded matching-run argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796934358326789). Let S⊂[0,b^n) be base-b words, m=|S|≥b^(n/2)/g, with at most G unordered representations for each sum. At digit cut j write e_j=1/w_j for the reciprocal effective rank of its prefix/suffix 0–1 matrix; equivalently, the probability that exchanging the suffixes of two independent uniform X,Y∈S stays in S. The estimates below do not resolve Erdős #40.

## The sparse-cut inequality

Let t_j be the probability that X,Y agree on their first j or last n−j digits, so the swap gives their original unordered pair. For any ordered sequence J=(j_1<...<j_k) of cuts,
    Σ_(j∈J) (e_j−t_j)
    ≤ G−1 + Σ_(i<k) min(1,C sqrt(G) g b^(-(j_(i+1)−j_i)/2)).
Here C is absolute for fixed base, and
    t_j ≤ min(1,C sqrt(G) g[b^(−j/2)+b^(−(n−j)/2)]).

For a fixed pair of input words, any two distinct nontrivial swaps can give the same unordered representation only when the words agree throughout the intervening digits. Indeed matching the first output word with the second output at the other cut would require equal prefixes before the earlier cut and equal suffixes after the later one, in which case these are both trivial swaps. Matching first output with first output requires agreement between the cuts. For each repeated nontrivial representation all intervening cuts give it too. Thus the repeats amongst successful cuts in J are charged to adjacent cut indices in J whose intervening digits agree. There are at most G−1 distinct nontrivial output pairs because the original representation always exists.

For a prescribed z-digit window value, erase the window and encode the remaining high and low parts as twice the low-digit scale times the high part, plus the low part. The guard means equal sums in the erased image imply equal sums of both parts separately, hence equal original sums. This image has span O(b^(n−z)), so each fiber has ≤C sqrt(G) b^((n−z)/2) members by the unordered sum budget. Consequently two independent words match in any specified length-z window with probability at most min(1,C sqrt(G) g b^(−z/2)). This proves all the charge estimates.

## A census independent of total digit length

For 0<epsilon≤1, the number of cuts with e_j≥epsilon is
    O_b( [1+G/epsilon] [1+log_b(2+sqrt(G)g/epsilon)] ).
In particular bounded g and fixed positive epsilon allow only boundedly many such cuts, with no log n factor.

Choose D=O_b(1+log_b(2+sqrt(G)g/epsilon)) large enough that the single-window bound at length D is at most epsilon/4. The two end bands of width D contain O(D) cuts. For the other candidate cuts t_j≤epsilon/2. Greedily choose a D-separated subsequence of them, retaining at least their number divided by D. On this sequence the left side of the sparse-cut inequality is at least k epsilon/2, and the right side at most G−1+(k−1)epsilon/4. Hence k≤4G/epsilon. This proves the stated bound. The argument uses all chosen marked cuts and retains the actual intervening separations rather than testing the longest matching run globally.
