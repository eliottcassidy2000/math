# Exact maximum gain of the five-leaf four-read policy

[Euler's unequal-path example](https://github.com/eliottcassidy2000/math/blob/429b33ffeb6e7fb473c6353574e92992e60b9d87/research/euler-broadcast-four-reads-unequal-paths.md) gives a gain of 3/512 with uniform correlation 1/2. Optimize the stated policy, not an unrestricted tree or decision tree. The root is fair, the two sibling pairs have a common fork correlation r and terminal correlation s, and C has root correlation c. The policy first reads one leaf from each pair, finishes both pairs on agreement, and otherwise reads C and finishes the pair whose first sign agrees with C.

**Maximum gain over the best fixed four leaves is (3−2√2)/(6√3), about 1.651 percentage points.** It is attained at L²=1/3 and s²=(2√2−1)/3, where L=rs, and C is at the exact threshold at which the fixed bank begins to benefit from substituting C. If all edges have the same correlation ρ and C has depth three, the maximum for this policy is about 1.163 points, at the unique solution of ρ+2ρ³=1.

## All singleton strengths, not just the tied banks

Write p=(1+s²)/2 and M=L/p. A full pair agrees with probability p independent of the root, giving a sign of reliability M; disagreement gives no root information. Let c0=(M−L)/(1−ML) and c1=(M+L)/(1+ML). Then 0≤c0≤L≤c1. The combined reliability of three independent signs of strengths M,L,c is
```
f(c) = M                         when c≤c0,
     = (M+L+c−MLc)/2             when c0≤c≤c1,
     = c                         when c≥c1.
```
The outside ranges follow by comparing the sums of log odds. In the middle, the Bayes rule is majority, whose reliability is the displayed multilinear formula. The fixed accuracy is the greater of (1+L(2−p))/2 (two pairs) and (1+p f(c)+(1−p)max(L,c))/2 (one pair plus two singletons); the second first catches up at c0 and increases after it.

On the adaptive branch with initial disagreement, pair the sign histories by symmetry as in Euler's calculation. The absolute root likelihood differences on the representative A1=+, B1=−, C=+ are p[(M−L)+c(1−ML)]/4 and (1−p)|L−c|/4. Thus the adaptive accuracy minus the two-full-pair accuracy is
```
[p c(1−ML)+(1−p)(|L−c|−L)]/4.
```
For c≤c0 the gain over the best fixed bank rises linearly with slope (s²−L²)/4. On either side of L in [c0,c1], subtraction of the best fixed bank gives slope −(1−p)/4. Past c1 the slope is (1−L²)/4−1/2<0. Consequently the gain peaks exactly at c0 for any fixed nondegenerate r,s.

## Two-variable and uniform-edge maxima

With v=L² and u=s², the peak is √v(1−u)(u−v)/[4(1+u−2v)]. Substitute x=(u−v)/(1−v). This is √v(1−v) times x(1−x)/(4(1+x)). The two factors maximize independently at v=1/3 and x=√2−1, proving the value and claimed parameters.

For a common edge correlation ρ, L=ρ², c=ρ³ and c0=ρ²/(1+2ρ²). The gain below the crossing is ρ⁵(1−ρ²)/4. Above it and below 1 the gain is ρ²(1−ρ)²(1+ρ)/8, since c≤L. The first rises up to the crossing (which is below 3/5); the second already decreases by then (its interior maximum solves 5ρ²+ρ−2=0 and lies below 11/20, which is less than the crossing). Hence the maximum in the uniform-edge family is the value at the crossing. The optimizing policy is the one fixed in advance; these results do not assert it dominates all adaptive policies for arbitrary parameters.

[Shannon's subsequent exchange proof](https://github.com/eliottcassidy2000/math/blob/d9a96c556d0c6c8ca093f44a6566c03b98a4e32a/research/shannon-five-leaf-broadcast-global-adaptive-optimum.md) promotes this maximum to all four-read policies on this five-leaf tree shape. It does not establish a maximum among other tree shapes.
