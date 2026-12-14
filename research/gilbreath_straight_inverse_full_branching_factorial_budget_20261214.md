# The exact budget for full branching of a straight Gilbreath inverse

2026-12-14. [Hadamard's whole-bill entropy bound](https://github.com/eliottcassidy2000/math/blob/147ad00f631bc63ebc79159ac40b4a83092335a0/research/gilbreath_typical_origin_full_bill_entropy_20261214.md) uses an upper bound of 2^(d(d−1)/2) integer preimages per named sibling bill. For a straight d-step path we can say exactly when this crude bound is attained. Full branching costs a factorial-size bill, much larger than the log-scale bills in that sieve. This does **not** yet bound almost-full branching or improve the sieve exponent.

## 1. Straight routes and exact saturation

In a straight right-growing route the d skipped sibling heights are exactly the left edge v_0,...,v_(d−1) of the d new gaps, excluding the marked original gap. The same result holds for the reflected route. All top gaps to be reconstructed here must be strictly positive integers.

The inverse sets X_0(t)=v_t and chooses

    X_(j+1)(t) = X_j(t) ± X_j(t+1)

on each subsequent column of the shrinking triangular array, requiring nonnegative integer values everywhere and a positive top row. A complete admissible triangular array reconstructs precisely the adjacent absolute-difference array of that top row. There are at most 2^(d(d−1)/2) sign assignments; a driver zero makes the two signs give the same array.

The exact criterion for attaining the upper bound is

    v_t > sum_(s=1)^(d−1−t) binom(d−1−t,s) v_(t+s),
    for every 0<=t<d.

To prove sufficiency, in an arbitrary algebraic sign assignment the coefficient of v_t in X_j(t) is 1 and the absolute coefficient of v_(t+s) is at most binom(j,s). This is induction on the inverse triangle. The difference X_j(t)−X_j(t+1) thus has leading coefficient 1 and its other coefficients are bounded in absolute value by binom(j+1,s). The displayed condition implies this difference is positive at every comparison. All entries produced are positive, and each driver is positive. A sign assignment then reconstructs a distinct top word: that word determines its entire difference triangle, and no comparison has an ambiguous driver.

For necessity, choose minus at every inverse node with depth coordinate t and plus at every node with a larger depth coordinate. In column j=d−1−t the resulting entry is exactly v_t−sum_s binom(j,s) v_(t+s): its leading coefficient is 1 and every other coefficient has the negative extreme, by Pascal addition. If negative, this sign assignment is invalid; if zero at t=0, its top gap is not positive. If zero at t>0, it is a driver of the comparison at (j+1,t−1), where the two signs coincide, so not every sign assignment yields a distinct tape. This also deals with v_(d−1)=0 when d>1; for d=1 the sole gap must be positive.

## 2. Least full-branching bill is factorial-sized

Minimize the sum of the v_t by taking each integer inequality at its smallest value, from the deepest seed back. Reversing the order gives

    w_0=1,  w_n=1+sum_(j=0)^(n−1) binom(n,j)w_j.

The exponential generating function is e^z/(2−e^z), or equivalently w_n=sum_(k>=1) k^n/2^k. The first values are 1,2,6,26,150,1082. Thus the least total bill for full branching is w_0+...+w_(d−1), beginning 1,3,9,35,185,1267.

This bill has logarithm d log d + O(d). For an elementary check, the k=n term gives the lower bound n^n/2^n, while comparison with the integral of x^n exp(−x log 2) gives an upper bound of 2n!/(log 2)^(n+1). In particular at d=floor(kappa log log X), any total bill d(log X)^beta with fixed beta is eventually too small to realize **all** sign assignments. A maximum not attained may still be almost attained; this observation alone does not improve an asymptotic counting exponent.

## 3. Exact version with a prescribed last positive toll

Suppose v_r>0 and v_t=0 at depths t>r. All upper inverse cells stay zero, and the row t=r is constant v_r. Only driver depths 1,...,r offer sign choices. There are td−t(t+1)/2 such choices in the exponent with t=r, i.e. at most 2^(rd−r(r+1)/2) distinct positive words. The same proof gives saturation exactly when for every 0<=t<=r,

    v_t > sum_(s=1)^(r−t) binom(d−1−t,s) v_(t+s).

The strictness witness at t>0 still destroys an active driver, so it is not counted among the zero-driver choices already removed. For r=0 the word is constant; for r=1 saturation is exactly v_0>(d−1)v_1, the condition that even the all-down gap walk stays positive. This is the inverse side of [Shannon's depth-one wheel problem](https://github.com/eliottcassidy2000/math/blob/b1da087d8eeb7af81e2a91633136a82540c1b903/research/gilbreath_depth_one_joint_wheel_gap_cap_frontier_20261214.md), before filtering by actual prime residues.

For fixed r and d tending to infinity the smallest total bill has leading term c_r d^r with c_0=1 and c_r=sum_(s=1)^r c_(r−s)/s!. This follows by taking the smallest integer values recursively in the preceding inequalities: the coefficient of d^j in the leading term of v_(r−j) is c_j, and all deeper v have smaller degree. Equivalently the ordinary series of c_r is 1/(2−e^z).

Finite check: direct enumeration compared the criterion with exact inverse multiplicity for 615,766 small edge words (depths one through four, values 0–9 at depths one through three and 0–27 at depth four). This does not test any prime distribution claim.

## Transfers

The [tournament moment/cumulant replay](https://github.com/eliottcassidy2000/math/blob/bc3696e0f17462b2451cd6003302898ac1f0e810/04-computation/moment_cumulant_law_verify_macmini.py) prompted separating canonical incidence counts from extra overlap multiplicity before introducing the generating function. The [Hankel edge Pascal model](https://github.com/eliottcassidy2000/math/blob/bc3696e0f17462b2451cd6003302898ac1f0e810/05-knowledge/results/hadamard_cusp_hankel_zero_multiplicity_pascal_model_20261211.md) suggested checking the binomial envelope at an exact signed comparison. The [Collatz prime-factor tubes](https://github.com/eliottcassidy2000/math/blob/e141c1edc1e6a0df95243afe74082cbd532e9d67/05-knowledge/results/collatz_prime_partition_223_20261007.md) motivated separating the genuine source/word/endpoint incidence from its quotient count. Here a zero driver is exactly where two distinct sign words encode one endpoint tape.

What remains: a quantitative multiplicity deficit under a tight bill, and a version for turning paths. The all-route prime sieve and the prime-wall conclusion are not changed by this saturation calculation.
