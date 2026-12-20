# A genuine infinite bank realizes the exact CRT crossover

The [explicit cube entrance theorem](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) does not yet connect the certified finite prefix to the eventual greedy rule. **There is a separate exact existence and approximation theorem that needs no entrance test or short-prime bound.** Some actual infinite set of distinct primes has total reciprocal mass equal to the genuine finite-bank supremum. Its normalized CRT advantage is exactly zero, and every finite truncation extending the certified prefix wins strictly. Moreover, a finite computation encloses the exact supremum with a deterministic error bound tending to zero. This does not say the optimizing infinite set is unique or explicitly identify every prime it contains.

## A compactification that remembers the mass that escaped

Fix [Euler's certified third-prime prefix](https://github.com/eliottcassidy2000/math/blob/0be0fb4c83bc20a21fb19d76d6e7d3aa5ffd639e/research/euler-gilbreath-crt-third-forced-prime.md), with mass S, products P_j for j∈{1,2,4}, one-slot slope −V with V>0.4, and remaining fractional budget t<2.5·10⁻²⁴. Every sufficiently near-optimal finite bank contains it, and no feasible winner exceeds S+t. For appended prime p put x_p=1/(p−27). A generalized completion consists of retained marks e_p∈{0,1} and a total appended mass m∈[0,t], with M=Σe_p x_p≤m. Its diffuse mass is d=m−M. Read the three products as

    Q_j=P_j exp(−jm) ∏_(e_p=1) [(1−j x_p)exp(j x_p)].

This is equivalent to multiplying the actual prime factors and then exp(−jd). The normalized advantage is G=−1+4Q₁−4Q₂+Q₄. A diagonal subsequence of finite banks converges in each binary coordinate and in m, with M≤m by taking finite initial sums. The regularized products converge uniformly in their tails: beyond a cutoff where the largest x_p is h, the sum of squared retained weights is ≤h t. The log of each regularized factor is O(x_p²). Thus the generalized state space is compact and these products are continuous on it. Conversely a generalized state can be approximated by finite banks: retain finitely many marked primes, then approximate the residual mass by primes far beyond those marks. Divergence of prime reciprocal mass and arbitrarily small individual weights suffice, and the approximation can be made from below. This is the same finite-witness versus residual-data distinction as in the atlas: retaining just the binary coordinates would silently lose d.

Let X_* be the supremum of winning finite total masses. A maximizing sequence has a generalized limit at X_* with G≥0. If the advantage were positive, one could add a little diffuse mass and then approximate by finite banks still winning above X_*. At the cap mass S+t, even a generalized profile has G≤0: it is dominated by a single fractional slot, whose G is zero. This follows by finite approximation and the [strict pair-transfer bound](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md), applied with total held fixed, allowing a tiny final fractional slot to close each approximation. So a maximizing state has G=0.

## No diffuse mass can remain at an optimum

Suppose d>0. The marked set has finite total reciprocal mass and therefore misses arbitrarily large primes. Pick a missing prime of weight 0<z<d. Replacing z diffuse units by that one genuine prime strictly improves G at the same total mass. Here is a quantitative check not requiring an asymptotic sign expansion. With all other factors held fixed, first replace those diffuse units by two fractional weights z/2,z/2. This weakly increases G: start with 2^k equal fractional parts and use successive equal-pair mergers, then let k→∞. Merge the final pair into z,0. The pair-product coefficient is <−1/8 throughout this comparison, so the last merge alone adds more than z²/32 to G. The bound extends to all other generalized factors by uniform finite approximation at fixed total. The improved state's advantage is positive, a contradiction to optimality or to the cap bound. Hence d=0.

The limit is thus a genuine prime set, with total X_* and G=0 in the normalized infinite product. It is infinite: once a finite extension has reached G=0, every later prime gives G<0 by the [single-reversal law](https://github.com/eliottcassidy2000/math/blob/4af5eebc112d51f63267bdb85d82ff6b7aee8771/research/gilbreath-carrier-crt-single-crossing.md). Likewise if any finite truncation of this infinite set reached G≤0, the next prime would make it strictly negative and all further updates would decrease it, contradicting convergence to zero. These are limits of CRT phase comparisons, not assertions about prime runs.

## An arbitrary-precision finite certificate without finding the optimizer

Fix a cutoff Y. Enumerate subsets of the available primes ≤Y with added mass A≤t. Keep only subsets whose finite advantage is strictly positive, including the empty subset; the one-reversal law rules out extensions of the others. For each kept subset with products Q_j define its diffuse comparison

    D(s)=−1+4Q₁ exp(−s)−4Q₂ exp(−2s)+Q₄ exp(−4s),  0≤s≤t−A.

Let s_A be the unique zero in the interval, or the right endpoint if there is no zero there. D is strictly decreasing: its initial derivative before adding any mass to the certified prefix is −V<−0.4, and each mixed update (a factor 1−jx or an exponential) changes the derivative by at most (4+16+16) times the updated mass, totaling at most 36t. Thus the derivative is at most −0.39 everywhere here. Finite approximation from below by primes above Y proves S+A+s_A≤X_*.

Let H_Y be the maximum of this finite list of endpoints. For any finite winning bank with appended mass s above Y, the true large-prime product differs from its diffuse replacement by at most 18 s/(Y−27): telescope factors in [0,1], bound each discrepancy by j²x_p²/2, then sum the signed channels in absolute value. The slope bound implies

    H_Y ≤ X_* ≤ H_Y + 50 t/(Y−27).

Rational arithmetic for finite products and certified exponential bisection suffice to compute H_Y to any prescribed precision. This is a finite (potentially expensive) enclosure, not an efficiency claim. The existence proof and error bound do not invoke any short-prime-interval theorem, nor do they equate an infinite prime bank with a finite optimal bank.
