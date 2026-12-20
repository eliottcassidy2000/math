# A wider four-read probe improves the mixed staircase feedback bound

[Euler's four-read adaptive gain](https://github.com/eliottcassidy2000/math/blob/03c04719a3dc57ac0866e78894217eddf88aae0d/research/euler-staircase-four-read-first-adaptive-gain.md) reaches a first-order slope 3/8+20/(3π²) at a common bulk location. A wider initial pair improves the lower bound to
```
3/8+116/(15π²) = 1.1585504868…
```
in units W|λ|/m with W=2x/(π√(1−x²)). This is **not** asserted to be the exact optimum. The infinite-offset optimization also admits finite upper certificates with an explicit truncation error.

## Improved feedback stencil

All positions are relative to an active length in the bulk. Write c=4/π². The normalized first-order raw score has one singleton per active bit and one term `−c (1/(a−j)−1/(b−j))² y_a y_b z_j` for each active pair a,b and inactive j. Its TV coefficient is half the uniform leaf-average absolute value, as in the [three-read adaptive proof](https://github.com/eliottcassidy2000/math/blob/21521436ac2fb4a0a925a1dcba837f4674ab1a6f/research/gilbreath-staircase-three-mixed-adaptive-optimum.md).

First read active positions −4 and 0.
- **Signs disagree:** read active −2. The lone opposite sign among the three active labels is then at an outer position. Read the inactive gap immediately next to that outer position, −3 or −1 respectively. After averaging over this last sign the absolute score is (16/3)c in either case: the column entries can be taken as −1,+1,+1/3 times 2/π with the first entry the outlier sign.
- **Signs agree:** read active −6. If all three agree stop with absolute score 3. Otherwise read inactive −5. The column at −6,−4,0 has entries −1,+1,+1/5 times 2/π. The lone opposite active sign is at −6, so the magnitude of the last-sign coefficient is `2·2·(6/5)c=(24/5)c>1`, and this is the absolute-score average.

Half the total raw average is `(1/2)[(1/2)(16/3)c+(1/4)·3+(1/4)(24/5)c]`, giving the stated slope. The key difference is leaving the *middle active* position unread until the disagreement branch. A first pair at distance two does not permit that particular use of the third read.

## Certifiable finite approximation of every four-read strategy

A depth-four binary tree uses at most 15 physical query names across all branches (repeats along a path can be omitted). For an integer H≥2, sort all named sites before running the tree. Replace any consecutive gap greater than H+1 by the member of {H,H+1} of the same parity. Translate back so the original first read remains at 0 if active, or 1 if inactive. The original order, each name's parity, and every gap that crossed no truncated consecutive gap are preserved. Whenever a pair changes distance, both its old and new distance are at least H and have the same sign; its reciprocal changes by at most 1/H. Every name now lies within distance 14(H+1) of the starting site. This is a compression of the **entire tree**, not independent rounding on different realized transcripts.

Each squared reciprocal difference in the raw score then changes by at most 8/H: the difference of the two arguments is at most 2/H and the sum of their magnitudes is at most 4. There are at most three such terms on any four-read leaf. If T_H denotes the exact maximum normalized slope on the finite strip of radius 14(H+1) about the start, the unbounded-offset optimum T satisfies
```
T_H ≤ T ≤ T_H + 12c/H.
```
The lower inequality uses physical realizability of any fixed finite strip in the growing sublinear bulk window. The upper inequality applies the compression to each allowed deterministic strategy, uniformly; randomization cannot increase the supremum. A finite Bellman replay for T_H keeps the named occupied signs, evaluates the absolute raw score at depth four, and maximizes the half-sum of the two child values over distinct next names. At the root maximize over first-name parity and average the first sign (global sign reversal gives equality). Divide the resulting raw average by two. Rational intervals for c give certified final bounds, since every terminal score is affine in c before the absolute value. This is an exact convergent bracketing scheme, not a claim that a particular strip already proves optimality of the improved stencil.

As in the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), preserving names across counterfactual branches is what makes the approximation legitimate. The result concerns uniform geodesics at binomial time and not actual prime adjacency.
