# Fixed-leaf electrical banks: sharp restricted limit and its finite-depth correction

[The effective-resistance recursion](https://github.com/eliottcassidy2000/math/blob/685b083067144c3aa087ff677a1d8e3170dd19fd/research/project11-selector-heavy-bank-effective-resistance.md) optimizes the largest matched score in a bank of n leaves. Here n≥2 and the arity F≥2 are fixed, but the fully charged depth d grows. In the **restricted** design consisting of this heavy bank and one unsplit outlier, require the outlier to be a heaviest class throughout the refined levels. The exact supremum over d in this class is
```
B_n = 4n/(3n+1).
```
The maximal ratio at depth d has the expansion
```
B_n − (B_n² β)/(2d) + O_(n,F)(d^−2),
β = n^−2 Σ_(j=1)^ceil(log_F n) [q_j(q_j−1)F^j + 2q_j r_j],
q_j = floor(n/F^j),   r_j = n − q_j F^j.
```
The limiting value is field-independent; the first correction is not. For three heavy leaves in binary this is 6/5−4/(25d)+O(d^−2). In ternary the correction vanishes. For five binary heavy leaves the expansion is 5/4−5/(16d)+O(d^−2).

## Electrical expansion

Put b=ceil(log_F n). In the optimal leaf-count balanced tree, the level-j prefix counts are q_j or q_j+1, and every leaf is alone after level b. Indeed branching into children whose counts differ by at most one recursively divides the large and small counts at each height into counts differing by at most one at the next. Let M be the Gram matrix on the n named leaves counting their shared levels through b (including the diagonal). At refined depth k≥b the full matrix is M+(k−b)I. The electrical solution has unit total mass and equal row scores, so with z=k−b,
```
R_k = [1ᵀ (zI+M)^−1 1]^−1
    = k/n + β + O_(n,F)(1/k).
```
Expanding the inverse gives β=(1ᵀM1−bn)/n². Each level contributes the sum of squared prefix counts to 1ᵀM1, giving the formula. In particular β≥0. More precisely if u_i are the row sums of M and ū is their mean, the next term in R_k is −Var(u)/(nz), with the population variance on the n leaves. The normalized electrical currents themselves are n^−1 + (ū−u_i)/(nz)+O(z^−2).

## Sharp limit and charged-depth correction

Let t=d−k be the number of unsplit levels. With the heavy bank at unit mass, the preferred outlier mass is x*=(t+R_k)/d, and the ratio is bounded above by d/(k+t x*), even when the outlier constraint makes that mass infeasible. To see the bound, the separate cost is k+t x under the stated constraint. The common cost is at most d(1+x)−max(dx,t+R_k); dividing, the result is increasing in x up to x* and decreasing thereafter. Since R_k≥k/n by Cauchy at each level, this ratio is at most [1−(1−1/n)(t/d)(1−t/d)]^−1≤B_n. Equality here is a supremum over growing depth; at finite even depths it is attained when the first refined level can put all n leaves in distinct children (n≤F).

For a matching asymptotic choose t=ceil(d/2) and the balanced electrical bank. The largest first child has at most ceil(n/F)/n of its mass: child entrance conductance is an increasing concave function of its leaf count that vanishes at zero, so its conductance per leaf is at most the average conductance per leaf over the other child counts. Thus the largest child's mass is at most (n+1)/(2n)≤x*, and the construction meets the outlier restriction. Smaller descendants remain below x*. The achieved denominator (common ratio inverted) is
```
1−(1−1/n) α(1−α)+αβ/d+O(d^−2),  α=t/d.
```
Conversely the elementary upper bound forces asymptotically maximizing α into, say, [1/4,3/4], where this expansion is uniform. Completing the square gives a lower bound 1/B_n+β/(2d)+O(d^−2) for that denominator over α. The rounded half-depth choice gives the matching bound, hence the stated first-order correction.

This does not optimize all flags on n+1 paths. The numerical coincidence with [the two-level finite-path envelope](https://github.com/eliottcassidy2000/math/blob/a71a3d52f0de88d2cee49e16422705083ae3022d/research/euler-selector-depth-two-all-parallel-paths.md) has a concrete explanation in this restricted class: its parameter n is the number of descendants sharing total heavy mass after resolution, so its minimal terminal collision mass is 1/n. This model is not integral descent.
