# The XOR median read has a Gaussian quantization frontier

Extend [Euler's two-address-threshold test](https://github.com/eliottcassidy2000/math/blob/db5ce14bb629a580fe8f698d05b095d74b2b5d1c/research/absolute-shtuka-two-bit-xor-sharp-two-address-thresholds.md) and [Hadamard's larger median test](https://github.com/eliottcassidy2000/math/blob/ad56dde83fc9803af75989135dbdb4421b231b04/research/absolute-shtuka-source-walsh-core-finite-median-repair.md). There is a sharp feasibility test for **any** address partition and any number m of views. As the address rank r grows, the frontier is the fraction of Gaussian variance retained by quantizing the address. This statement only tests classical scalar couplings of view **median signs** with address bins, not the pinned source's rank-valued data or its all-threshold scalar covariance obstruction.

Let Z be the standardized Gaussian address. From the source pair correlations, the requested mean for each median sign given Z=z is
```
g_r(z) = 2 Phi(z/sqrt(r−1)) − 1.
```
Keep exact fair independent pairs for the m signs. For any fixed partition P of the address, let g_P=E[g_r(Z)|P]. The full address read is also allowed by taking g_P=g_r(Z). Let L_m be the polygonal interpolation of s² on the sign-sum grid −m,−m+2,...,m. Then the comparison reports admit one scalar sign/address coupling **if and only if**
```
E L_m(m g_P) <= m.
```

## Exact feasibility

With S the sum of the signs, the prescribed pair marginals demand E S²=m and E[S|P]=m g_P. The smallest conditional second moment is L_m(m g_P), realized by interpolating the two adjacent grid points. The largest is m², realized by interpolating endpoints −m and m. If the minimum is at most m, mix these two conditional experiments with a common mixing probability chosen to make E S²=m. Then choose a sign vector uniformly among all words of sum S. Exchangeability gives the requested conditional individual mean and exact pair independence, because global means vanish and all pair correlations have sum E S²−m=0. The same construction works with the address itself as the conditioning variable and with nonatomic bins. This supplies a coupling for the reports on the stated projections, not full view–address Gaussian pair laws.

Since 0<=L_m(x)−x²<=1 throughout the grid interval, the threshold is determined up to O(1) views by the range of E g_P² when that range is of order 1/r. With the full address read we have exactly E g_r(Z)²=(2/pi) arcsin(1/r): use two conditionally independent view Gaussians given Z, whose unconditional correlation is 1/r, and read their median signs.

## The fixed-threshold asymptotic frontier

For K>=2 address intervals, let D_K be the maximum of Var(E[Z|P]) over K-interval partitions of a standard normal. Equivalently define it as a supremum; no optimizer is needed for the proof. For fixed K, when m/r tends to a positive finite number, the sharp separating ratio for **some** K-bin test to refute the scalar coupling is
```
m/r = pi/(2 D_K).
```
More precisely, below that ratio by any fixed amount all such tests admit a coupling for sufficiently large r; above it by any fixed amount some test fails. The same statement has D_infinity=1 for the full address read.

Indeed sqrt(r) g_r(Z) tends in L² to sqrt(2/pi) Z by Taylor expansion at zero and the global bound |2Phi(t)−1|<=sqrt(2/pi)|t|. Conditional expectation is an L² contraction, so convergence of the squared conditional norms is uniform over **all** partitions. Consequently the largest E g_P² is (2D_K/pi+o(1))/r. Substitute this into the exact criterion and use its additive at-most-one grid error. This also separates the possible range r<m<(pi/2−ε)r: the full scalar Gaussian pairs already fail covariance, but even a completely resolved address with only view medians cannot detect it.

For one address threshold (K=2), D_2=2/pi and the ratio is pi²/4. To see the claimed optimum, a split at a gives D(a)=phi(a)^2/[Phi(a)(1−Phi(a))]. Write h(a)=phi(a)/(1−Phi(a)); the log derivative of D is h(a)−h(−a)−2a. The derivative h'(x)=h(x)(h(x)−x) is strictly less than one because 1−h'(x) is the positive conditional variance of a standard normal above x. Thus D decreases for a>0 and is symmetric, proving the median optimum. More address cuts increase the captured Gaussian variance up to one. None of these repairs asserts that a common scalar law exists for the unprojected source.
