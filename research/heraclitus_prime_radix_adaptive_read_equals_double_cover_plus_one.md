# One wrong window: the adaptive optimum is the minimum double cover plus one

Let a finite family of *physical* reports reveal the indexed tape entries in named subsets of a finite site set. Distinct physical starts are allowed to reveal the same subset. The tape is arbitrary over an alphabet with at least two symbols. Reports may not be reread, and one whole report can be false. Suppose every site lies in at least three available reports. Then

    optimum fixed = smallest triple-cover size;
    optimum adaptive = smallest double-cover size + 1.

Thus [the binary cyclic-Lukas result](https://github.com/eliottcassidy2000/math/blob/f2885beb1ee1dddbd2cd84c66b9ac58f9f4f1de3/research/ramanujan-gilbreath-cyclic-lucas-sharp-adaptive-slab.md) does not require two exact tilings, just a minimum double cover that might have uneven multiplicities. Apply this to [the odd-prime packet obstruction](https://github.com/eliottcassidy2000/math/blob/a7548afc89a63f3f8d6c2f9918b8e499f3c267b4/research/gilbreath-prime-radix-lucas-cyclic-cover-quantization.md): depth 7 on nine ternary sites takes **four adaptive or five fixed** reads, even though an exact triple cover is impossible.

## Proof for any named subset family

Fixed necessity: if a site is read at most twice, the all-zero tape and a tape marked only there differ on at most two reports; mix their differing reports to spend at most one lie under either tape. Fixed sufficiency is majority on each coordinate.

On the adaptive all-zero path every site must occur twice, since a mark at an uncovered or singly covered site could be entirely hidden. If the procedure stops at the minimum double-cover size, removing its last report leaves a site with only one previous hit that the last report supplies. A tape marked at that site uses its only lie on that previous hit. At the last query report the mark truthfully, or as the sole lie of the zero tape. The two transcripts agree and end at the budget, excluding that worst-case budget.

For the upper bound, read a minimum double cover. A site with three or more reports has a forced majority. A twice-covered site can be ambiguous only when its two values disagree. Pick such a site. Choosing either value names the one report that must have lied; deleting it leaves a clean cover of the whole tape. The two values therefore name at most two possible entire tapes. One unused report through that site can be trusted because the lie is spent. If no such disagreement exists, the tape is already determined. This proof handles forbidden physical starts by computing the double and triple covers in the available family; if a site has fewer than three total possible reports, one adversarial lie makes recovery impossible even with feedback.

## Rounded budgets for one nonfull prime-radix digit

On Z/p^m, suppose the Lucas window has one nonfull digit with allowed interval length k in [1,p−1], and every other digit is full. Its cardinality is k p^(m−1). A minimum cover of multiplicity at least r has size **ceil(pr/k)** for 0≤r≤k p^(m−1).

Counting incidences gives the lower bound. For the upper bound partition starts into layers by fixing all digits except the nonfull one. Each complete layer of p starts contributes exactly k reports per site: when testing a site only the nonfull digit matters, and the borrow from lower digits is common to the whole layer. For a partial layer of b starts use the cyclic balanced word with entries floor((i+1)b/p)−floor(ib/p), i mod p. Every consecutive k-position interval of that word contains floor(kb/p) or ceil(kb/p) starts, since the sum telescopes even at wrap. Therefore M chosen starts via full layers and one partial layer give minimum coverage floor(kM/p), attaining the count. This proof works at any position of the nonfull digit, including with carries.

For one wrong report the exact costs are ceil(2p/k)+1 adaptive and ceil(3p/k) fixed, provided k p^(m−1)≥3. For ternary depth 7, use three starts in the bottom residue classes 0,1,2; each site has two reports. Reserve a distinct physical start in a covering residue class for the final check. With e≥1 wrong reports and s erasures, the same majority argument gives upper bound ceil(p(2e+s)/k)+1, whenever every site has at least 2e+s+1 available reports: an ambiguous site must have exactly 2e live reports split e/e, spending all errors and erasures, and deleting the reports that contradict one proposed value leaves a complete clean cover. This last upper bound is not claimed sharp for multiple faults.

This is an indexed support observer only. Odd-prime binomial support is not asserted to be the exact visible support of an integer apex or to enforce Gilbreath's wall.
