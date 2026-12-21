# A balanced matching refresh mixes in two steps, not one

This is a total-variation extension of [Euclid's spectral formula](https://github.com/eliottcassidy2000/math/blob/338300f4235c805617df5ee52de8cde8bb67ca1e/research/euclid-balanced-slab-matching-exact-spectrum.md), its [biased crossover](https://github.com/eliottcassidy2000/math/blob/ca0c66f66000e504c0ac8ed93b5594082ebb861c/research/euclid-biased-slab-matching-spectral-crossover.md), and the [balanced matching concept](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-matching-refresh-and-lucas-parity.md). The mathematical walk is the balanced case of the transversal refresh in [Amireddy–Behera–Srinivasan–Sudan, §3](https://arxiv.org/html/2507.03193v1).

Let W be the walk on m-of-2m sets that matches the current set X to its complement uniformly, then keeps one endpoint of each pair independently and fairly. Let pi be uniform and let phi,Phi be the standard normal density and distribution function. Uniformly in integers t≥2,

    TV(W^t(X,·),pi) = (phi(1)+o(1)) (2m)^(1−t)   as m→∞.

But at t=1 the limit is

    2[Phi(sqrt(2 log 2))−Phi(sqrt(log 2))] = 0.1660640749...

Both results hold unchanged after identifying opposite sets. In particular the small nonconstant eigenvalue 1/(2m) does not make the first refresh close to uniform in total variation.

## One step: the radial law is sufficient

All densities from X are constant on shells with K=|X∩Y|, so TV agrees exactly with TV of the shell laws. Under W, K is Bin(m,1/2). Under pi its mass is binom(m,k)^2/binom(2m,m). Under the scaling (2K−m)/sqrt(m), the lattice laws converge locally to N(0,1) and N(0,1/2), respectively. To see the local statement directly, apply Stirling to the two masses on |k−m/2|≤R sqrt(m), for fixed R; the relative errors are uniform o(1) there and both tail masses go to zero uniformly as R→∞ by the variance bounds. The equal-density crossing in the unscaled standard normal variable is sqrt(log 2). Integrating the difference on the central interval gives the asserted TV limit.

More generally for one biased step, if the bias q_m obeys sqrt(m)q_m→c, the same Stirling argument gives TV(N(c,1),N(0,1/2)). On the opposition quotient use the folded laws |N(c,1)| and |N(0,1/2)| instead. For c=0 there is no loss from folding.

## Two or more steps: isolate the quadratic component

The one-step density relative to pi is binom(2m,m)/(2^m binom(m,k)). Its squared L2 norm is exactly (m+1) binom(2m,m)/4^m, by cancellation on each shell, so its centered norm is O(m^(1/4)). In particular there is no bounded one-step L2 comparison.

Euclid's eigenvalues have lambda_2=1/(2m), lambda_4=3/[4m(m−1)], no odd levels, and decrease with even degree. Hence the part of the t-step density in levels ≥4 has L2 norm at most O(m^(1/4)) lambda_4^(t−1). Relative to (2m)^(1−t), this is O(m^(1/4) [3/(2(m−1))]^(t−1)), which vanishes uniformly for t≥2.

For the surviving second layer put Z=2K−m and sigma²=m²/(2m−1), its stationary variance. The radial degree-two spherical function normalized to equal one at X is

    H_2(K) = (Z²−sigma²)/(m²−sigma²).

Indeed it is orthogonal to the constants by construction and to the first layer by the reflection symmetry of the stationary radial law (the unique radial linear direction is Z). The second-layer projection of the point mass density is d_2 H_2, where d_2=binom(2m,2)−2m=m(2m−3): the diagonal of an invariant orthogonal projection is its rank divided by the number of sites, making the diagonal of the kernel relative to pi exactly d_2. The centered t-step density is therefore d_2 lambda_2^t H_2 plus the bounded remainder.

The same Stirling calculation yields Z/sigma→G, a standard normal. Its fourth moments are bounded: model Z by the sum of m signs drawn without replacement from m plus and m minus signs, so the expectations of products of distinct two and four signs are −1/(2m−1) and 3/[(2m−1)(2m−3)]. Expanding the fourth power gives O(m²). Consequently E|Z²/sigma²−1|→E|G²−1|=4 phi(1). Inserting this in half the L1 norm of the second-layer density gives the claimed prefactor. All fair densities are invariant under opposition, so quotienting preserves their TV exactly; it simply folds the sufficient statistic.

Finite replay by summing the four cells of the X/current overlap partition: at m=8,16,24,32,48 the one-step TV is approximately .15713,.16552,.15921,.16606,.16343, and 2m times the two-step TV is .18445,.23145,.23009,.22457,.23855 (limit phi(1)≈.24197). This is a stationary-law statement for the artificial balanced model. It does not identify a mixing mechanism for consecutive primes or bound Gilbreath heights.
