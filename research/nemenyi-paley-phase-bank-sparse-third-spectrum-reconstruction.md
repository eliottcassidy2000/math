# Half a Fourier strip of third moments recovers a Paley phase bank

Let p be an odd prime, N the nonsquares in F_p, and A a nonempty proper subset of F_p. Define the shifted count C_A(t)=#{x in A : x+t in N}, and its centered version f_A=C_A−|A||N|/p. For a Paley tournament this is a named three-arc extension count when A is itself the candidate set from the first two tests. The argument also works for arbitrary A, and at p=1 mod 4 for the corresponding undirected character test.

The full autocovariance recovers the overlap profile of A, as in the [lag formula](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7859f86fbdc749c32bbdbc606b7c28/research/euler-gilbreath-paley-ramp-full-autocovariance.md), but it does not determine A up to translation. The centered third correlation
```
T_A(s,t) = (1/p) sum_u f_A(u) f_A(u+s) f_A(u+t)
```
does. In fact **only the (p−1)/2 coefficients at frequencies (1,k), 1<=k<=(p−1)/2, are enough**, with no covariance or mean supplied. This is a sufficient reading budget, not a lower bound on the number of measurements.

Write the Fourier transform with the factor 1/p and the character exp(−2πikx/p). Its two-variable version gives
```
hat T_A(k,l) = hat f_A(k) hat f_A(l) hat f_A(−k−l).
```
For k≠0 no factor hat f_A(k) vanishes. Indeed this coefficient is p times the product of the indicator coefficients of A at −k and N at k. For any nonempty proper S in F_p, a zero nontrivial coefficient would imply that the rational polynomial sum_{x in S} X^x is a multiple of 1+X+…+X^(p−1), by irreducibility of the prime cyclotomic polynomial. Since the degrees agree at most and the coefficients are zero or one, this would make S empty or full. This avoids any further character-sum estimate.

Suppose A and B agree on the stipulated strip. Put r(k)=hat f_B(k)/hat f_A(k) for nonzero k, and write m=(p−1)/2. The common coefficients imply r(1)r(k)r(−k−1)=1. Since f_A,f_B are real, let a_k=log|r(k)| and let v(k)=r(k)/|r(k)|. Then
```
a_(k+1) = −a_1−a_k,           v(k+1)=v(1)v(k)     (1<=k<=m).
```
The first recursively alternates between a_1 at odd k and −2a_1 at even k. But m+1=−m in F_p, so a_(m+1)=a_m and a_1=0. The second recursively gives v(k)=v(1)^k; the same closing condition gives v(1)^p=1. Conjugacy extends the phase relation to the other frequencies. Thus f_B is a translate of f_A. Dividing its nonzero Fourier coefficients by the fixed nonsquare kernel recovers the indicator of B up to translation and a constant. Two nonconstant zero-one indicators cannot differ by a nonzero constant, so B is a translate of A. The empty and full banks both have identically zero centered data and were correctly excluded.

## Why the second-order read is insufficient

At p=7 use A={0,1,3} and B=−A={0,4,6}. Their differences have the same multiset, hence the common non-square convolution gives identical autocovariances at every lag. They are not translates. For the integer-scaled centered signal g=7f, the exact zero-lag cubic sums sum_t g(t)^3 are −378 and 1680. So a third-order read already separates this pair.

As a separate simpler option, if one nonconstant anchor bank A is known and a second bank B is unknown, their **full cross-covariance** separates every nonempty proper B without a residual unknown shift. At frequency k≠0 it gives conjugate(hat f_A(k))hat f_B(k); the known anchor coefficient is never zero, so each unknown nonzero mode is read directly. Discarding the lag origin would reintroduce translation ambiguity.

The reconstruction concerns the exact finite wheel bank. It does not recover consecutive-prime starts, nor does it identify rational rank from a Paley elliptic trace. Compare [the finite rank-blindness witness](https://github.com/eliottcassidy2000/math/blob/aa5eebc22549793039b1d5b3fae94607897665f5/research/shannon-paley-elliptic-full-card-rank-blindness.md).
