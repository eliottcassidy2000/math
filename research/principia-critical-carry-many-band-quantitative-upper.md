# Many angular bands give a 1/log r upper error

For the unrestricted integer critical length, with C*=4 log(17)/(π² log(81/64)),
```text
L_min(r) <= C* r³ + O(r³/log r).
```
This improves the quantitative strict-slack estimate in the [single-band proof](https://github.com/eliottcassidy2000/math/blob/122b212d673ed40d221488d0e17a0ea36748a84d/research/hadamard-principia-quantified-chebyshev-sign-slack.md): the angular chart has order η^(-1) separated switch bands, and the narrowness of any one band affects only a fixed number of factors in the interpolation denominator.

## 1. Slack across many named switches

Use n=r+1, the average u of profiles sign U_r(1−2x/t) for t uniform on [1−η,1], zero past x=t, and write s=n arccos(1−2x). Assume nη→∞. As in the linked proof the bulk x≥K/(n²η²) has 1−|u|≥c, with fixed K,c. In the angular chart this bulk begins no later than W=B/η for an absolute B.

There are also m_0=floor(κ/η) disjoint angular slack bands J_k, 1≤k≤m_0, for sufficiently small fixed κ>0. Their centers are within 1/10 of kπ and their lengths are comparable to η k. Indeed the kth switch under a dilation t has angular position
```text
s_k(t)=2n arcsin(√t sin(kπ/(2n))).
```
Its derivative in t is between absolute positive multiples of k, uniformly in these k. Take J_k as the image of [1−0.6η,1−0.4η]. The shifts from kπ for the whole dilation interval are O(ηk), so no adjacent switch can enter J_k when κ is small. For each s∈J_k the two outer dilation subintervals of length 0.2η give opposite signs, providing uniform slack. The bands are contained in [0,W] by increasing B if needed.

## 2. Interpolate across bands instead of inside one band

For deg p<r normalize integral_0^1|p|=1 and set f(s)=p((1−cos(s/n))/2)/n². The endpoint Legendre bound gives |f|≤1 on the entire real axis. For complex z, |f(z)|≤exp(|Im z|): multiply by exp(i(r−1)z/n) and apply maximum modulus to the resulting polynomial in exp(iz/n) in the upper half-plane, and use the opposite exponential below. Cauchy's bound gives sup |f^(m)|/m!≤(e/m)^m.

If at least half the normalized mass lies in the bulk the slack is already constant. Otherwise sup_[0,W]|f|≥2/W², since the mass there integrates |f(s)|(n/2)sin(s/n)ds and that Jacobian is bounded above by s/2. On every J_k the Jacobian has an absolute positive lower bound (s≥π−1/10 and W=o(n)). Let T=integral_0^1 (1−|u(x)|)|p(x)|dx. Choose a fixed integer M, independent of η and r, large enough that m=M m_0≥16W. In each J_k use the central halves of M equal bins to select M points. Every sample satisfies |f|≤C_M T/η (each bin has length ≳η/M and carries uniform slack). Samples in one band are separated by at least cη/M. Samples from bands k and l are separated by at least c|k−l|. Therefore the denominator of a Lagrange term at a sample in band k is at least
```text
(cη/M)^(M−1) · c^(M(m_0−1)) · [(k−1)! (m_0−k)!]^M.
```
The numerator on [0,W] is at most W^(m−1). Since (k−1)!(m_0−k)!≥(m_0−1)!/2^(m_0−1) and W/m_0=O(1), the sum of absolute interpolation coefficients is at most exp(K_1/η): the power of 1/η from the same-band factors has fixed exponent M−1. The interpolation error is at most (eW/m)^m=o(W^(−2)). Comparing with the known supremum yields
```text
T >= exp(−K_2/η).
```

## 3. Transfer back to integers
Use η=A/log r with A large enough that the strict support slack is at least r^(−1/4), and N=ceil(C*(1+3η)r³). The [sharp leading-constant proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) now applies with uniform errors: discrete moment and moving-average errors are O(r^(−1/2)) using width ceil(√r), and quotient-rounding error divided by b=17^r is exponentially small. In the support comparison the tail integral is at least 1/2, since (2) there implies the absolute signed prefix is at most the tail; alternatively, apply the identity against u and keep the unneeded slack term over the full interval. More directly and without a tail-size proxy, the proof of (2) gives an additive slack T≥r^(−1/4) under the chosen normalization, so it pays both the smoothing error and the small reduction of the bank radius. The bound above follows. Neither this rate nor the pinned-phase problem is asserted sharp.
