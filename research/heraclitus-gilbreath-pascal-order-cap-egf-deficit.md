# The factorial-weighted cost of imposing a Pascal order cap

Let X_n be the optimal growing Pascal prefix and X_n^(R) the coordinatewise optimum when signed positive subset tests are imposed only through order R. Use the [exact capped bank](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md), the [unrestricted exact sum](https://github.com/eliottcassidy2000/math/blob/200ee5c0a947f821d2424d843ebe74997adf487d/research/gilbreath-positive-pascal-unrestricted-factorial-asymptotic.md), and the [first two factorial corrections](https://github.com/eliottcassidy2000/math/blob/1ef4ba7884d952ca82f0045160afe54bc915b522/research/heraclitus-gilbreath-pascal-factorial-two-correction-terms.md). The comparison here is the sum of **factorial-weighted offsets**, not the [sum of coordinatewise capped/unrestricted ratios](https://github.com/eliottcassidy2000/math/blob/cafe6b27ed805e7643ed8ad830a5a154ec12a6fe/research/gilbreath-pascal-moving-order-gaussian-crossover.md).

Put eta=1/e, B=1+eta(1-eta)/2 and A equal to the positive asymptotic amplitude for the unrestricted offsets. Then
`
e(e+1) - sum_{n>=0} X_n^(R)/n!
  = A R^(-eta) [1/eta - sqrt(pi/2) R^(-1/2)
                + (1/6 + B/(1+eta)) R^(-1) + O(R^(-3/2))].
`
The half-order correction is the surviving capped tail; its constant term is a different endpoint count from the ratio crossover. This does not describe occurrence of primes.

## 1. Split the sums at the last coincident offset

Let m=R+1. The optimal banks coincide through m. The capped bank thereafter follows its fixed affine recurrence, exactly
`
X_(m+k)^(R)=(X_m-d_R)R^k+d_R,    d_R=(R X_R-X_(R+1))/(R-1).
`
The unrestricted ratio X_(R+1)/X_R=R-eta+O(R^-1) gives d_R/X_m=O(R^-2). Thus the weighted capped tail beyond m is
`
(X_m/m!) [S_R+O(R^-3/2)],  S_R=sum_{k>=1} R^k m!/(m+k)!.
`
Indeed the correction multiplying S_R is O(R^-2), S_R=O(sqrt R), and the remaining constant d_R contributes only O(R^-3) relative to X_m/m!. Equivalently S_R=m! R^-m exp(R) times the Poisson(R) upper tail at m, with **strictly** more than m hits. This split uses m=R+1, not R.

## 2. The endpoint constant in the capped tail

Write t=k/sqrt R. For k<=sqrt R log R, the log of the kth factor in S_R is
`
- sum_{j=1}^k log(1+(j+1)/R)
 = -t²/2 + (-3t/2+t³/6)/sqrt R + O((t+t²+t^4)/R).
`
The positive quadratic Taylor term supplies the cubic t³/6. The omitted k beyond this window contribute less than any inverse power: up to R the factors have Gaussian decay by log(1+x)>=x/3 on [0,2], and thereafter the adjacent ratio is at most 1/2. Exponentiating on the retained window gives an integrable error O(R^-1) times a Gaussian and a polynomial in t, hence O(R^-1/2) after summation. The leading Riemann sum over k>=1 contributes sqrt(pi R/2)-1/2+O(R^-1/2); the next sum contributes the integral of (-3t/2+t³/6) exp(-t²/2), equal to -7/6. The latter Riemann-sum error is O(R^-1/2). Hence
`
S_R = sqrt(pi R/2) - 5/3 + O(R^-1/2).
`
Since X_m/m!=A R^(-1-eta)(1+O(R^-1)), the capped tail is A R^(-1-eta)[sqrt(pi R/2)-5/3+O(R^-1/2)].

## 3. Subtract the capped tail from the unrestricted tail

The unrestricted factorial correction gives X_n/n!=A n^(-1-eta)(1+B/n+O(n^-2)). Summing from n=R+2, the integral and first endpoint term yield
`
sum_{n>=R+2} X_n/n!
 = A R^(-eta) [1/eta + (B/(1+eta)-3/2)/R + O(R^-2)].
`
Subtract the capped tail; the two endpoint constants combine as -3/2+5/3=1/6. The lower-index terms cancel identically. In particular, replacing the finite order by infinity in the weighted sum has a leading loss of order R^-eta and a genuine intermediate correction of order R^-eta-1/2. No analytic input about distribution of primes enters the calculation.
