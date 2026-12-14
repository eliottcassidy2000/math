# Quantitative consensus for partially labeled, growing Type II menus

**Proved localization of rational labels.** Fix m≥4 and a prime p>mK². A row Y∈[1,K] has D_Y=mY−1. On *any subset* of the rows, assign a reduced nonzero rational label u/v, v>0, satisfying vp≡u mod D_Y. We count short Type II witnesses only on those labeled rows, in the same convention as [the square-divisor-ray classification](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md). A label need not be available at all on an unlabeled row.

* For a fixed finite menu, all but O(K/√log K) of the **labeled** rows have one common label. The covered witness count is at most (1+1/m)K+O(K/√log K).
* For menus that grow with K, almost every **labeled** row still has one label whenever the height H satisfies H² log(2H)=o(log K), in particular H≤(log K)^α with fixed α<1/2. The number of exceptions is bounded explicitly in (1).
* The singleton labels −m and −1/m from the one-chart proof attain the coefficient. This neither bounds witnesses on unlabeled rows nor proves [Erdős–Straus #242](https://grandchallenge.ai/MATH-PROGRAMME/erdos/problems/0242/), which remains open.

This structural conclusion is separate from the now stronger [universal Type II count](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md), which needs no labels. It removes the totality hypothesis in the [finite-menu gluing argument](https://github.com/eliottcassidy2000/math/blob/c654d72463bc37f8d992a2d77c8c362f4d2110b4/research/erdos_straus_finite_rational_menu_rigidity_20261214.md). That proof needed labeled CRT overlaps. Here we instead sieve each label by the primes assigned to other labels, or to none.

## 1. Prime ownership and the secondary-label count

Let H bound the height and let L be the number of distinct labels. Put B=max(2H²,m,2) and z=floor(K^(1/16)). For each prime ℓ in (B,z], at most one menu label can satisfy vp≡u mod ℓ: if two did, their nonzero cross determinant of absolute value at most 2H² would be divisible by ℓ. Partition the supporting primes into disjoint sets S_i, and let μ_i=sum_(ℓ in S_i)1/ℓ. Let μ be the sum over **all** primes in (B,z], including primes without an owner. A row labeled i avoids the single class mY≡1 mod ℓ for every prime in (B,z] outside S_i. The elementary sieve in §3 bounds that row count by
```
O(K exp(−μ+μ_i) + K^(2/3)).
```
Choose an index i_* maximizing μ_i, even if its label happens not to occur. For every other index μ_i≤μ/2, since the supporting sets are disjoint. Convexity of exp on [0,μ/2] bounds exp(μ_i)−1 by (2μ_i/μ)(exp(μ/2)−1); the case μ=0 is immediate. Sum over the secondary labels and use Σ μ_i≤μ to obtain
```
number of secondary labeled rows
  ≪ K (L exp(−μ) + 2 exp(−μ/2)) + L K^(2/3).                 (1)
```
In particular, avoiding one label's forbidden primes is not the only bound: the *sum* over the menu pays only one square-root term, not L such terms.

The elementary estimates in §3 imply exp(−μ)≪_m log(2H)/log K in the stated range. With fixed menu this proves the first row claim. With H≤(log K)^α, note L≤2H². The secondary count in (1) is o(K) whenever H² log(2H)=o(log K). For comparison, the [independent complementary large-sieve proof](https://github.com/eliottcassidy2000/math/blob/2f70bd802feddf47ed6a3c518f9866da56e080c3/research/erdos_straus_partial_rational_menu_large_sieve_erdos_20261214.md) obtains a two-chart product bound for fixed menus. Formula (1) controls the aggregate of all secondary charts with a single square-root term, permitting the growing-menu conclusion.

## 2. From labeled rows to labeled witnesses

For the label u/v, a covered witness injects into solutions of
```
Y=a c h,  a,c,h≥1,  gcd(a,c)=1,
v a+u c=j(m a c h−1).
```
This necessary equation does not divide by v; nonunits on a row can only enlarge the counted candidate set. The cited classification separates a zero-quotient ray, square-divisor rays, and a finite residual, and gives a cutoff Y≤O_m(H³) for every residual row. On all rows below that cutoff together, there are O_m(H^9) candidates even when the label changes: at most Y² choices of a,c per row, and then h and j are determined. On any later row one label gives at most 1+τ(Q) rays, with Q≤H for a square-divisor family; each ray gives at most one witness. Thus on those rows the maximum number per label per row is O_ε(H^ε), using the elementary fixed-ε divisor bound.

The maximizing label's rays have total slope at most 1+1/m by the classification. Counting the coprime positions on its square-divisor rays has an additive O_ε(H^ε) error after adjusting ε: each progression contributes an error at most τ(a) by inclusion–exclusion, summed over a²|Q. The total secondary contribution is bounded by H^ε times (1), plus the low-row residual. For fixed menu this is O(K/√log K). For H≤(log K)^α with α<1/2, choose ε small enough that α(2+ε)<1 and αε<1/2. Each error term is o(K). No uniform bound is claimed for rational heights growing faster.

**Hostile finite example.** With m=4, K=3 and p=283, row 2 fits −4 modulo 7 and row 3 fits −1/4 modulo 11, but row 1 fits neither label modulo 3. Indeed 283≡3 (mod 7), 4·283≡−1 (mod 11), and 283≡1 (mod 3). So an exact all-rows glue conclusion does not follow from partial labeling; the asymptotic result concerns all but a small part of the labeled rows.

## 3. Self-contained sieve estimate

For an arbitrary set F of forbidden primes at most z, take R=floor(K^(1/3)), and use the squarefree divisors d≤R of ∏F. Write g=Σ_d 1/φ(d). Let y_r=μ_M(r)/(φ(r)g) on these divisors, with μ_M the Möbius function, and choose λ_d by the divisor inversion
```
λ_d/d = sum_(k: d k≤R, dk supported on F) μ_M(k) y_(dk).
```
Thus λ_1=1, |λ_d|≤d/φ(d), and Σ_(d:r|d) λ_d/d=y_r. If a row avoids the forbidden primes the sum of λ_d over d|D_Y equals one. Squaring and counting all rows, using one residue class per squarefree d, gives at most
```
K Σ_(d,e) λ_d λ_e/[d,e] + O((Σ_d |λ_d|)^2)
 = K Σ_r φ(r)y_r² + O(R²) = K/g + O(R²).
```
The equality uses gcd(d,e)=Σ_(r|d,e)φ(r). The error bound follows from d/φ(d)=Σ_(r|d)μ_M(r)²/φ(r) and convergence of Σ_r μ_M(r)²/(rφ(r)).

In the unrestricted product G=∏_(ℓ in F)(1+1/(ℓ−1)), weight a squarefree divisor by 1/φ(d) and normalize by G. This chooses each prime independently with probability 1/ℓ. The mean log d is at most Σ_(ℓ≤z) logℓ/ℓ≤2 log z: since floor(z/ℓ)≥z/(2ℓ), use the corresponding prime factors of z!. Markov's inequality with log R shows that a fixed positive fraction of G lies in d≤R, so g≫G≥exp(Σ_(ℓ in F)1/ℓ). This is uniform over F, and gives the claimed row bound.

For completeness, ∑_(ℓ≤t)1/ℓ=log log t+O(1) in the precision used here. The elementary lower direction follows because the product ∏_(ℓ≤t)(1−1/ℓ)^−1 dominates the harmonic sum through t. For the upper direction compare that product to ζ(1+1/log t)≤1+log t: the difference between their log factors through t is O(Σ_(ℓ≤t)(logℓ)/(ℓ log t))=O(1), by the same factorial estimate. This yields exp(−μ)≪_m log(2H)/log K.

**Interface.** The row divisibility relation is the marked incidence graph. The total-menu approach needs overlaps as labeled vertices. The sieve approach uses the complementary prime set of each label, so deleting even a large fraction of rows does not remove the constraint on any row that remains labeled. What it cannot constrain is the witness count on that deleted portion.
