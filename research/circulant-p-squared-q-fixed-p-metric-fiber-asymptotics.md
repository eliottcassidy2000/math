# Which mixed-prime metric ambiguities survive when q grows?

Fix odd p and let q→∞ over primes different from p. Use the [exact p²q fiber census](https://github.com/eliottcassidy2000/math/blob/ff2a8ea4301a3db1114021776f47a31be37795b0/research/circulant-p-squared-q-all-metric-fibers-and-closed-census.md). Two different local limit laws control the four-chart and eight-chart counts. This is for the labelled cyclic metric, not unlabelled tournaments or frieze realizability.

Put a=(p−1)/2, r=(p−1)/2, B=binom(p,r), λ=r(p−r)/(p(p−1)), and c_p=(2/π)^a/√p. Then the numbers F4,F8 of labelled metric fibers of the indicated sizes satisfy
```
F4 ~ (1/4) · 2^((p+q−2)/2 + pqa) · (c_p q^(−a))^a
F8 ~ (1/8) · 2^(p−1+(q−1)/2) · B^((q−1)a)
                  · (√p · (2π(q−1)λ)^(−a))^a .
```
In particular, an exceptional chart almost surely has a four-chart fiber as q grows, and its lone normalized nonzero mask is the p² packet C. Almost all eight-chart fibers come from the joint row/column type rather than the three priority types.

## Four charts: one child-sum test dominates

The count N_C in the exact formula contains J(q)=Σ_j binom(q,j)^p. By the central binomial local estimate and summation at scale √q,
```
J(q) ~ 2^(pq) q^(−a) (2/π)^a / √p.
```
For completeness the probability weights near j=q/2+x√q are asymptotic to q^(−1/2)√(2/π)exp(−2x²); raising to power p and integrating gives the constant. The omitted tails are bounded by the binomial exponential tail times the maximum atom to power p−1. The exponential growth rate of N_C in base two is 1/2+pa per unit q. All other mask counts have strictly lower exponential rate. For AD this uses J(p)/2^(p²)≤(max binomial atom at length p)^(p−1)< 2^(−(p−1)), hence (log₂J(p))/2<1/2+pa. For BD use Σ_j binom(p,j)^q ≤ (p+1)B^q, and for ACD bound the number of column sequences by B^(q−1). The remaining explicit counts are smaller directly. Subtracting the eight-chart contributions does not change the leading term.

## Eight charts: a collision in a fixed-dimensional lattice

Let h=(q−1)/2. Each of the h plus columns can be encoded by the r positions of its minus signs, and each of the h minus columns by the r positions of its plus signs. Row sums zero is precisely equality of the two sums of indicator vectors. There are B^(2h) vectors before testing. Let X,Y be independent uniform r-subset indicator vectors, and project X−Y to the first p−1 coordinates. This integer walk is aperiodic: zero and each unit coordinate vector belong to its support (swap the chosen coordinate with the omitted p-th coordinate). Its projected covariance is 2λ times the leading principal (p−1) block of I−J/p, hence determinant (2λ)^(p−1)/p. The return probability after h steps is
```
√p (4πhλ)^(−a) (1+o(1)).
```
This follows by Fourier inversion: the characteristic function has modulus below one away from the origin by the stated support, and its Taylor quadratic at zero gives the Gaussian integral after scaling angles by √h. Multiplying by B^(2h) gives the row/column matrix count M. Since B>1, M^a tends to infinity exponentially, killing the three G terms next to G M^a in the exact eight-chart census.

For p=3 this gives M ~ (3√3/(2π(q−1)))·3^(q−1), consistent with the exact squared-multinomial formula. The collision law concerns named independent sign columns. It is not a license to assume independent prime-gap values in the [actual-run collision bound](https://github.com/eliottcassidy2000/math/blob/8e81687d29de77cb9b64c8652cdc00059b5b3fd8/research/gilbreath-actual-prime-residue-runs-collision-span-tradeoff.md).
