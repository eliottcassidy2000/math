# Closed beta-function constants for Gaussian folding

The one-lane constant in the [Hellinger](https://github.com/eliottcassidy2000/math/blob/b589a5b6d99f769320ad4d6b4432219cf18f286e/research/euler-gilbreath-full-flip-hellinger-crossover.md) and [testing](https://github.com/eliottcassidy2000/math/blob/61ea2ea41616904eb2487434a62b2e62d9b771c9/research/gilbreath-full-cube-testing-overlap-crossover.md) crossovers is

    K_H = B(3/4,3/4)/sqrt(2π) = (√2/π) Γ(3/4)^2.

More generally, for 0<p<1 the folded lane L=exp(−a²/2) cosh(aZ), Z standard normal, satisfies

    1−E L^p/[2^(1−p) exp(−p(1−p)a²/2)]
      ∼ K(p) exp(−p²a²/2)/a,
    K(p) = (1−p) B(1−p/2,1−p/2)/(p sqrt(2π)),

uniformly for p in a compact subinterval of (0,1). The denominator is the sum of the p-moments of the two weighted components. To see the coefficient, set u=aZ; the exact integral has bracket e^(pu)+e^(−pu)−(e^u+e^(−u))^p and overall prefactor exp(−p²a²/2)/(2a sqrt(2π)). The bracket is bounded between zero and exp(−p|u|) by concavity and the larger summand, allowing dominated convergence.

For the integral, substitute t=e^(2u) and use the positive mixed-derivative representation

    1+t^p−(1+t)^p = p(1−p) ∫_(0)^1 ∫_(0)^t (s+v)^(p−2) dv ds.

Integrate the t variable first against t^(−1−p/2), giving (2/p) v^(−p/2). Now the v integral is s^(p/2−1) B(1−p/2,1−p/2), and integrating s contributes another 2/p. The substitution also contributes the factor 1/2. Consequently the bracket integral is 2(1−p) B(1−p/2,1−p/2)/p, proving the general coefficient and the closed value at p=1/2.

These constants describe the Gaussian fold only. In the testing crossover the extra factor 2^(−1/3) still comes from moving the saddle, not from changing the value at p=1/2.
