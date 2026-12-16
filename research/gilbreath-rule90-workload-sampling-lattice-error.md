# Read-weighted scale sampling has a sharp oscillating testing error

In the two-value Rule 90 model, let U choose s uniformly from 1≤s<2^m and V choose there with probability proportional to the exact individual-read bill Q(s). The [popcount polynomial](https://github.com/eliottcassidy2000/math/blob/aa40c9715cd6d875f36dc4cd68458b4611554bb5/research/gilbreath-rule90-scale-spectrum-exact-popcount-polynomial.md) and [middle-mark savings](https://github.com/eliottcassidy2000/math/blob/13a637ec5e800b128a1b808eff8938c980b00234/research/gilbreath-central-mark-exact-mean-savings-and-conditional-scale-law.md) give a sharp distinction. Under workload sampling the law of W=popcount(3s) is exponentially close in TV to Binomial(m,2/3)+Bernoulli(4/5), independent. Uniform scales instead give Binomial(m,1/2)+Bernoulli(2/3), up to exponentially small TV. The value Q itself is likewise close to the corresponding 2^W−2 law (map the formal W=0 output to 0 if desired).

Put
  q=log₂(3/2), C=q log(2q)+(1−q) log(2(1−q))=0.014507546248…
  k_m=ceil(mq+log₂(5/3)), x_m=k_m−mq,
  b₀=log(q/(1−q)), b₁=b₀−log 2.
For the distributions on the actual positive scales (or on their observed Q), the overlap of U,V is asymptotic to
```
exp(−m C) / sqrt(2πm q(1−q))
  × [ ((1+2 exp(b₀))/3) exp(−b₀ x_m)/(1−exp(−b₀))
      + ((1+4 exp(b₁))/5) exp(−b₁ (x_m−1))/(1−exp(b₁)) ] .
```
The equal-prior testing error is half this overlap. This retains the bounded lattice factor instead of replacing it by a constant, in the spirit of the [Pell first-passage lattice tails](https://github.com/eliottcassidy2000/math/blob/ca7047436ce57ff2de4718f60caffd4156017cef/research/collatz-pell-first-passage-exact-oscillating-tail-prefactors.md). The scale law is not a prime-gap distribution.

## Reduction and proof

Let P_m be the approximate uniform distribution of W, and tilt it by 2^W to get R_m. Tilting its independent bits replaces 1/2 by 2/3 and 2/3 by 4/5. The exact popcount generating function weighted at z=2 has coefficientwise error bounded in ℓ¹ by O((sqrt 7)^m), up to an absolute factor: a paired factor is 1−2z+4z² after substituting 2z, with coefficient absolute sum 7. The total tilted mass grows like 3^m before uniform-scale normalization. Passing from 2^W to Q changes total unnormalized mass by O(2^m), by the exact average-savings formula. Thus the weighted W law differs from R_m by O((sqrt 7/3)^m+(2/3)^m), and the approximate unweighted law has error O((sqrt 3/2)^m).

At the level of testing the actual scale, compare V with the law proportional to 2^W on the same actual scale space. Their TV distance is O((2/3)^m), by the loss of unnormalized mass just computed. For the latter comparison W is exactly sufficient. When observing Q instead of the scale, the transformation Q=2^W−2 is exact outside the isolated-bit scales. Those exceptional scales have tilted mass O((λ(4)/3)^m), where λ(4)=(1+sqrt 17)/2, again exponentially small. All these errors are o(exp(−mC)/sqrt(m)).

For the two approximating W laws the likelihood ratio is 2^W/[(5/3)(3/2)^m], so the overlap is P_m(W≥k_m)+R_m(W<k_m). For a binomial with parameter p and w=mq+O(1), Stirling gives the mass as exp(−m D(q||p)−(w−mq)D'(q||p))/sqrt(2πm q(1−q)), uniformly for bounded shifts. Here D(q||1/2)=D(q||2/3)=C, by q log 2=log(3/2); the two derivatives are b₀>0 and b₁<0. Mixing in the final Bernoulli bit multiplies the local mass by (1+2e^b₀)/3 or (1+4e^b₁)/5 respectively. Summing the upper and lower tails uses the limiting consecutive-mass ratios e^(−b₀), e^b₁. The binomial consecutive ratios are monotone away from these thresholds, so domination by a fixed geometric tail justifies the asymptotic sums. If the threshold is an exact integer tie, assigning equality to either law leaves the overlap unchanged.
