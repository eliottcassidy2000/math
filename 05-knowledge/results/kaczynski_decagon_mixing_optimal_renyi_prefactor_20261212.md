# Rényi prefactor for optimal biased decagon seam mixing

[Shannon's conditional Fourier law and optimal exponential allocation](https://app.slack.com/archives/C0CR5PHT4LR/p1797076089416745) determine the rate, while [Euler's two-fair-edge formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797076112957129) gives an exact special case. For arbitrary **fixed** biases 0 <= b_i < 1, the finite-bank optimization, to exponentially small absolute error, is a weighted power-mean problem. At the three-versus-two transition the active rate can agree while the prefactor changes.

Use independent arm edges sampled with probabilities p_i and orientation magnitudes b_i. The observable is the total variation between the joint law of (deficit, full capacity vector) and the same capacity law crossed with a uniform deficit. Denote this distance by V_m(p) for m draws. Put c_i=1/(1-b_i) and label c_1 as a largest cost. All logarithms below are natural.

## The exact entropy expression up to exponential error

**All-three region, c_1 < c_2+c_3.** Put C=c_1+c_2+c_3, lambda_*=1−2/C, and

    pi_i = 1−2 c_i/C.

These pi_i are positive and sum to 1.

**Two-edge region, c_1 >= c_2+c_3 (including the critical line).** Put D=c_2+c_3, lambda_*=1−1/D, and on labels 2,3 put pi=(c_3/D,c_2/D). The candidate allocation has p_1=0.

In both cases there is rho<lambda_* (depending on the fixed biases) for which, for m tending to infinity,

    min_p V_m(p) = (lambda_*^m/2) · exp(H_[m/(m−1)](pi)) + O(rho^m).

Here H_q(pi)=log(sum_i pi_i^q)/(1−q) is Rényi entropy. In particular the leading constant is exp(H(pi))/2, where H is Shannon entropy. The allocation attaining the displayed precision can be recovered from

    lambda_i = lambda_* pi_i^(1/(m−1)) / sum_j pi_j^(m/(m−1))

on the relevant indices; use the affine formulas for lambda below. Generally it differs from rate balancing by order 1/m. This does not claim an exact finite optimizer, nor a uniform error when the biases move with m.

For c=(2,1.5,1) the prefactor is about 1.2760 instead of the 1.5 obtained by equalizing the three effective weights exactly. At a fixed critical cost vector, dropping the most biased direction achieves the optimal prefactor even though the entire interval of rate-balanced allocations has the same exponential base.

## 1. Split the three exponents with a strict overlap gap

For one sampled edge e, define f_i(e)=1 on e=i and f_i(e)=b_e otherwise. On a given bank let A_i be the product of f_i along the bank, the absolute coefficient of character i. Shannon's formula gives

    max_i A_i/2 <= TV_cond <= (sum A_i)/2.

The upper bound also follows directly from Fourier inversion. Consequently the difference from (sum A_i)/2 is nonnegative and bounded by half the sum of the three pairwise minima. Each minimum is at most its geometric mean. By independence,

    0 <= (1/2)sum_i lambda_i^m − V_m(p)
      <= (1/2)sum_(i<j) eta_ij^m,

where lambda_i=sum_e p_e f_i(e)=1−sum_(e≠i)w_e, w_e=p_e/c_e, and eta_ij=sum_e p_e sqrt(f_i(e)f_j(e)). Also V_m(p)>=max_i lambda_i^m/2, by taking expectations of a single Fourier lower bound.

At every rate-minimizing allocation, eta_ij<lambda_* for every pair. Indeed Cauchy–Schwarz gives eta_ij<=sqrt(lambda_i lambda_j), so only tied dominant pairs need a check. In the all-three case both their own edge types are sampled; their f profiles cannot be proportional because b_i b_j<1. In the two-edge case labels 2 and 3 are both sampled throughout the rate-optimal face. The same argument works for the pair 2,3; a tie involving label 1 is possible only at the all-three endpoint of the critical face, where all are sampled. The continuous overlap bound is therefore uniformly bounded by some rho<lambda_* on a neighborhood of the compact rate-optimal set. Outside this neighborhood the max-lambda lower bound has a fixed exponential gap above the supplied candidate. Thus every true optimum for sufficiently large m lies in the neighborhood, and there the displayed sum-of-powers surrogate is accurate uniformly to O(rho^m).

## 2. Optimize the surrogate

Since sum c_i w_i=1, in the all-three region direct substitution gives

    sum_i pi_i lambda_i = lambda_*.

Minimizing sum lambda_i^m subject to that weighted mean gives the allocation in the statement by the Lagrange multiplier equation m lambda_i^(m−1) proportional to pi_i (strict convexity). Its lambda entries converge to lambda_*, hence its probabilities are feasible for large m, since the rate optimum is strictly interior. The minimum sum is

    lambda_*^m [sum_i pi_i^(m/(m−1))]^(-(m−1)).

In the two-edge region, the exact weighted mean instead is

    c_3 lambda_2 + c_2 lambda_3 = D−1 + (c_1−D)w_1.

It is at least D−1. Ignoring the nonnegative lambda_1^m gives a lower bound by the same weighted-mean optimum, now in two variables. Take w_1=0 and the corresponding power-mean minimizer on the face; this makes the bound sharp up to an exponentially small contribution from lambda_1^m, since lambda_1 tends to 1−2/D<lambda_*. The argument remains valid at c_1=D. This proves the claimed error at the true optimum as well as an explicit allocation attaining it.

The result concerns the seam's sampling model. It does not assert uniformity over arithmetic comparisons or any of the projective fill ensembles.
