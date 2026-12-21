# Every four-extra Collatz collision is one core with a unit tail

Extend [Littlewood's sharp four-extra threshold](https://github.com/eliottcassidy2000/math/blob/df2d9ad67f8326106f93d892f51414231198408b/research/littlewood-collatz-overlapping-budget-transfers-exact-four-extras.md), keeping [Principia's public inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) as a read-only source. At depth r≥3 and total halving budget r+4 there are **exactly r−2 doubled endpoint residue classes**, and there is no larger fiber. Every pair is the known collision at some core depth k=3,…,r, with r−k copies of valuation 1 appended to both words. Thus the number of represented endpoint residues modulo 3^r is binomial(r+3,4)−(r−2). Below a bounded positivity cutoff a residue may not yet supply a positive predecessor; above it the count describes actual odd predecessors.

## Reverse carry automaton

For a word read from right to left, let s_j be the sum of its first j reversed letters. Its endpoint residue is the rational sum Σ_(j=1)^r 3^(j−1)/2^s_j modulo 3^r. The denominators are units mod 3. For two words, put e=s_j−j and f=t_j−j, M=max(e,f). Multiply the difference of the partial sums by 2^(j+M)/3^j to obtain H. A full coincidence forces H integral at each stage: the unprocessed terms are divisible by 3^j. Conversely integrality through depth r gives the required congruence. Appending letters updates H by
```
3H' = 2^(1+M'−M) H + 2^(M'−e') − 2^(M'−f').
```

Strip a common final suffix before starting this automaton. The first agreement with different final letters needs four excess halvings: otherwise the shorter core contradicts the existing sharp lower bound. Thus every stripped letter was 1; the core still has four extras. Orient the words so e<f at the first step. The possible initial states are 021, 045, 131, 241, where the digits stand for (e,f,H). Enumerating e≤e'≤4 and f≤f'≤4 in the displayed recurrence gives this closed reachable state list:
```
021 -> 121,145,321,343
045 -> none
121 -> 121,145,321,343
131 -> 231,431
145 -> none
231 -> 231,431
241 -> 341
321 -> 431
341 -> 341
343 -> 442
431 -> none
442 -> none
```
Only 442 is accepting, and the only route to it is 021, an arbitrary number of loops through 121, then 343 and 442. The core is therefore unique at each length k≥3. These paths read precisely the published core words: at k=3 they are (1,3,3) and (2,4,1); at k≥4 they are (1,3,1^(k−3),3) and (2,3,1^(k−4),2,1). The existing carry identity gives predecessor separation two, unchanged by appending a common tail.

Cores with different appended-tail lengths cannot reuse a word. The first core word ends with last nonunit letter 3, and the second ends with last nonunit letter 4 or 2 followed by one unit. Within each type the number of appended units determines the core depth. If distinct pairs represented the same residue they would give another pair sharing a word, impossible. All other words thus have singleton fibers. This isolates a small, exact inverse ambiguity; it neither imposes the word on an arbitrary orbit nor proves descent.
