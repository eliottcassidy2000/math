# Mirror-half Fourier budgets: the actual all-mass Pareto frontier

The [seven-clock vector tradeoff](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md) and the [larger prime mass-two frontiers](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/research/riemann-arithmetic-tensor-two-orbit-leakage-linear-frontier.md) extend to **all** masses in the index-two prime family. The key is stronger than a weighted-sum argument: every multisite defect is dominated on both individual budgets by every one-outlier defect, away from the small seven-clock (whose own two-orbit result is [already proved](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md)).

## Mirror-half theorem

Let G be any finite odd abelian group of size N. Partition the nontrivial characters into mirror halves Q and -Q, choose one omitted character from each, and score each remaining half by the sum of negative log Fourier moduli of the normalized measure. For N>=13 and every integer mass m>=3, **every measure with at least three occupied sites costs strictly more on each half than every one-outlier measure**. For N>=11, the same assertion holds for m>=4. The result prices these two half-sums; it doesn't apply to three separate budgets or arbitrary smaller orbits.

For a one-outlier of distance d, write h for its odd order and u=m-1. The sum over a full mirror half is
```
T(d) = (N/(2h)) log(m^h / (u^h+1)) < (N/2) log(m/(m-1)).
```
Indeed every h-th root appears N/h times when the characters are evaluated at d, and the product of u plus those h roots is u^h+1. Conjugate pairs have equal modulus, so every mirror half contributes exactly half of the full cost. Omitting any character only lowers it.

For a competing measure with site masses n_x let P=sum_(x<y) n_x n_y and put D_chi=1-|mu_hat(chi)|². Parseval gives sum over a full mirror half D_chi=N P/m². A single omitted character costs at most 4P/m² by the two-sample cosine expansion. At least three sites gives P>=2m-3. Thus the mean deficit across the (N-3)/2 visible characters is at least
```
a(4r-6r²),      r=1/m, a=(N-4)/(N-3).
```
Jensen converts this to a per-half cost lower bound of (N-3)/4 times -log(1-a(4r-6r²)). This is at least the preceding strict one-outlier upper bound if
```
(1-r)^alpha >= 1-a(4r-6r²),      alpha=2N/(N-3).
```

For m>=4 and N>=11 it suffices to use a=7/8, alpha=11/4. The difference of the two sides is concave on [0,1/4], is zero at 0 and positive at 1/4: the endpoint check is exactly 4*3^11>29^4. Concavity follows from alpha(alpha-1)<12a. Larger N makes the inequality easier. For m=3, the only multisite pattern is (1,1,1), whose mean squared modulus on either visible half is at most 1/3: before the omission the sum is (N/3-1)/2, and the removed term is nonnegative. Jensen gives cost >=(N-3)log(3)/4. This beats the one-outlier upper bound since 2^(2N)>3^(N+3) for N>=13, checked at 13 and increasing thereafter.

For two occupied sites, replacing the weights k,m-k by 1,m-1 at the same distance cannot raise any cost, because every squared-modulus loss is proportional to k(m-k). Thus the true Pareto frontier is computed entirely from one-outliers in the stated range. In the index-two doubling-prime family beyond 7, this proves the frontier for every mass: for the marks of absolute size 1 and 2 on opposite halves and p=4s+3, the nondominated distances are s+1,...,2s+1, exactly (p+1)/4 choices. The proof is that the full half cost is distance-independent for prime p; the two omitted absolute indices along a distance d are d and min(2d,p-2d). These are both strictly improved by moving from d<=s to s+1, and strictly trade against each other thereafter. At mass two only the endpoints can win scalarization; at mass at least 11 the [one-outlier curvature theorem](https://github.com/eliottcassidy2000/math/blob/940c92a3a1fadb337b05568924d504c97983a5bb/research/euclid-arithmetic-tensor-one-outlier-orbit-frontier-curvature.md) therefore applies to the actual, not merely restricted, frontier. The [p=23 all-mass result](https://github.com/eliottcassidy2000/math/blob/331845d9c34e1c03e39f26b480beace5beab8eb6/research/lagrange-arithmetic-tensor-orbit-pareto-all-masses-23.md) is a special case.

## Allow several omitted comparisons

If at most t>=1 characters are omitted in each half, domination still holds for every integer mass m>=3 whenever N>=24t+1. With s<=t omitted, the same estimates take a=(N-4s)/(N-1-2s) and alpha=2N/(N-1-2s). Uniformly a>=10/11 and alpha<=25/11. The same concavity argument now works on [0,1/3]; the endpoint check (2/3)^(25/11)>13/33 is the exact integer inequality 2^25 * 11^11 > 3^14 * 13^11. This is a sufficient threshold, not claimed sharp.

This is a theorem for formal marked norm registers, not an identification of the arithmetic tensor stage or a theorem about actual primes.
