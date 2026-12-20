# Exact two-read feedback at every prescribed common contrast and joint-TV radius

[Gauss's equal-strength envelope](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md) optimizes over the common contrast; [Hadamard](https://github.com/eliottcassidy2000/math/blob/edf14b9ba4e6a5b1a5116647e3a4f8be18b8636b/research/hadamard-broadcast-high-floor-global-gap-plateau.md) independently closes the large-TV plateau. The whole two-parameter surface is exact without optimizing away the strength. For any binary experiment on a fair root, with all named single-report contrasts equal to d and every root-plus-pair TV to the matched star at most δ, the largest adaptive advantage is
```
min { d/2, (1−d)/4, d(1−d)/4+δ/2 }.
```
In particular the smallest radius to reach the fixed-d plateau is d(1+d)/2 if d≤1/3 and (1−d)^2/2 if d≥1/3. The attainment in the latter case uses a perfect policy, and in the former case its accuracy is (1+2d)/2, generally not perfect.

For the upper bound, [the row-oscillation inequality](https://github.com/eliottcassidy2000/math/blob/fed52c23d33f5714ea4181779250c225b42bb190/research/broadcast-two-read-high-floor-unrestricted-frontier.md) gives d/2, and the baseline first-read error gives (1−d)/4. Under the matched star the two unconditional continuation gains are at most ld/2 and rd/2 for the two minority likelihoods l,r with l+r=1−d. Each can increase by at most δ/2 under the matched-marginal checkerboard perturbation. The better fixed continuation captures one of the two actual branch gains. The adaptive gap is therefore at most the mean of the gains, d(1−d)/4+δ/2.

For equality let q=(1−d)/2 and s=1−q. Choose A with symmetric accuracy s, B with probabilities of plus (0,d), and C with plus rates (1−d,1), ordered by root minus/plus. Conditional on root plus, C is deterministic. In the independent A,B table add κ to the cell A−,B+, add κ to the opposite cell and subtract it from the two others, where
```
κ=min(δ, s d, q(1−d)).
```
Conditional on root minus use the reflected, continuation-swapped edit. Nonnegativity is exactly the two cell capacities in this minimum. Each of AB and AC has joint TV κ, because one conditional checkerboard is edited and the other is not; BC retains its matched law since one report is deterministic at each root.

With A first, B can correct only the A− branch, giving unconditional gain (q d+κ)/2. On the A+ branch its other possible Bayes improvement has doubled likelihood excess s d−κ−d≤0. C provides the same correction on the other branch. BC has accuracy s because the ambiguous outcome (neither one-sided report fires) has equal likelihood under the two roots. Thus the fixed optimum is s+(q d+κ)/2 and the adaptive accuracy is s+q d+κ. The claimed upper bound is attained, since q d+min(s d,q(1−d))=min(d,q).

### Archive traces

- [Single marked component in arithmetic comparisons](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): do not optimize away the marked strength coordinate before matching the same two tables.
- [Smoothing cut and Adams Smith slots](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md): the digit budget has a first exhausted slot; here explicitly min(s d,q(1−d)) with a unique changeover at d=1/3.
- [Marked Collatz budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): tracking the same valuation word and offsets across scale distinguishes a true first hit from a crossing of a proxy; the two exhausted cells here are exact events, not just an upper bound on TV use.
