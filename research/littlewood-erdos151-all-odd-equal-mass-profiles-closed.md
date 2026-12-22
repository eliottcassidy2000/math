# All odd equal-mass Ferrers profiles are now compared exactly

Dec 22, 2026. Strengthening [k>=144,d<=k/16 jump cutoff](https://github.com/eliottcassidy2000/math/commit/137b85f9dae971355cb6d43f537807eac3295af3) together with [Hadamard's exact through-1001-row median census](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e). 

**Theorem.** At every odd row count, among the profiles with total positive and negative masses equal (t=1/2), the balanced sign count k=(m-1)/2 is uniquely optimal up to complement. For all m>=1003 the comparison is analytic, with explicit elementary constants; m<=1001 follows from the verified exact weighted census. Thus the entire residual all-row weighted question is now just pinning the mass of every optimizer to t=1/2, not comparing centered sign counts.

Let m=2n+1, k<=l, d=l-k odd, D=n-k. Write J_s=(4^s/binom(2s,s)-1)/(2s). The exact energy identity gives F=(J_k+J_l)/2+E with E>=0, and the balanced odd profile has F=J_n.

## Near profiles: k>=144, 3<=d<=k/9

The cited explicit jump calculation proves for every d>=3 and k sufficiently near balance

    k^(3/2) E >= sqrt(d)/(3sqrt(pi)) *
                  [1-(15/8)sqrt(d/k)]/(1+d/k).

Its budget at any optimizer is strictly less than sqrt(pi)/8, by discrete convexity of J and the Wallis inequality. The earlier note used the increasing interval d/k<=1/16, but the same bound covers d/k<=1/9. Indeed g(x)=x(1-(15/8)x)/(1+x²) has derivative sign of 1-(15/4)x-x². It increases and then decreases on [0,1/3], so the minimum on [sqrt(3/k),1/3] is at an endpoint. At k>=144, both endpoint values of sqrt(k)g(x)/(3sqrt(pi)) exceed sqrt(pi)/8:

- x=sqrt(3/k): the value is bounded below by its value at k=144, already verified by 8sqrt(3)-15/4 > 3pi(49/48).
- x=1/3: sqrt(k)g(1/3)>=12*(9/80)=27/20. Thus 27/(60sqrt(pi))>sqrt(pi)/8 since 18/5>pi.

Consequently no such near unbalanced equal-mass profile is optimal, without any local limit or asymptotic remainder.

## Far profiles for n>=501: d>k/9

This entire region is excluded by the grouped **even terms alone**. The exact sequence J_s is strictly convex as proved in the preceding note, and

    J_s-2J_(s+1)+J_(s+2)
      = 3 a_s/[2s(2s+1)(2s+3)] - 1/[s(s+1)(s+2)],
    a_s=4^s/binom(2s,s)>sqrt(pi*s).
 
Let D0=floor(n/20). From d=2D+1>k/9=(n-D)/9, we have D>(n-9)/19 >= D0 for n>=501. At the fixed sum 2n, convexity makes J_(n-D)+J_(n+D) nondecreasing in D, or equivalently the same monotonicity holds for J_(n-D)+J_(n+D+1) at fixed odd sum 2n+1. It is therefore enough to exclude the latter sum at D0.

The symmetric second-difference sum at D0 uses indices s from n-D0-1 through n+D0-2, with triangular multiplicities totaling D0². They satisfy 475<=s<=1.05n. On this range

    J_s-2J_(s+1)+J_(s+2)
      >= s^(-5/2)*[3sqrt(pi)/(8(1+1/(2s))(1+3/(2s)))-1/sqrt(s)]
      > 0.61*s^(-5/2) > 0.54*n^(-5/2).

The constants are elementary (use s>=475, pi>3.14 and (1.05)^(5/2)<1.13). Thus

    J_(n-D0)+J_(n+D0)-2J_n > 0.54 D0² n^(-5/2).

The remaining extra step on the larger index loses no more than J_n-J_(n+1)<sqrt(pi)/(4 n^(3/2))<0.444 n^(-3/2) by the Wallis formula. For n>=501 we have

    D0²/n >= (n/20-1)²/n >= (501/20-1)²/501 > 1.15.

Consequently

    J_(n-D0)+J_(n+D0+1)-2J_n
        > (0.54*1.15-0.444)n^(-3/2) >0.

This excludes all far profiles by convexity and the nonnegative CDF energy. In the remaining near case with n>=501 and d<=k/9, k>=9m/19>144, so Section 1 applies whenever d>=3. The balanced d=1 case is genuinely attainable at equal masses by the exact deletion identity.

Combining the two cases proves every centered comparison for n>=501; the cited low-row exact census through m=1001 closes all smaller n. Strictness is inherited in the finite range from its exact median checks.

## Relation to the outstanding step

The proof does not assume that t=1/2 is globally optimal at an unbalanced profile; some unbalanced profiles have a different minimizing mass. What it establishes is a global comparison **conditional on t=1/2**. For the unrestricted weighted local tariff one still needs a uniform effective proof that every global optimizer above the finite census is pinned to equal masses. Hardy's proposed quantitative energy/drift route is a promising complementary direction. No unrestricted Erdős #151 claim.

Archive splices: [odd/even metagraph resolvents](https://github.com/eliottcassidy2000/math/commit/d9ba4ffb85a16caa926dd1762415c148f139b6ef) motivate separating the two parity shores; [March runner spectrum growth](https://github.com/eliottcassidy2000/math/commit/8a7d2a2c36151f4af491e2dc384b060273b7e4c8) suggests a monotone boundary ledger; [144 explicit jump comparison](https://github.com/eliottcassidy2000/math/commit/137b85f9dae971355cb6d43f537807eac3295af3) gives the near-shore integer cutoff. The analytic near/far split avoids scanning millions of equal-mass cases.
