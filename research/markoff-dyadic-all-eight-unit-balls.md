# All eight mod-4 unit balls of the dyadic triangular example

Retain the polynomial and E=2^m, m≥2 of the [marked dyadic chart](https://github.com/eliottcassidy2000/math/blob/54f838f2e3233270afdb8bd12659e2bf2553a5b1/research/markoff-hurwitz-actual-dyadic-square-product-chart.md). Of the eight mod-4 unit boxes, four have product sign +1 and give exactly that chart; the other four have product sign −1 and give a uniform output on the single coset a−1−E + 2^(m+4) Z_2. Product sign means the product of the three representatives ±1 of the mod-4 classes. In particular the four nonresonant boxes need one extra initial divisibility digit, then lift regularly with exact density.

The sign changes on x,y,z do not change any of the pure E-th powers; they change only the sign of the product term. Start in the all-positive box after these sign changes, perform the same triangular shear, and fix X=exp(4t), Z=exp(4v). Put A=exp(4E(t+v)) and l=t−u+v as in the marked chart. The negative product sign gives the l-dependent expression A exp(−4El)−E exp(4l). The difference from its value at 0 divided by 8E is an integral restricted series f(l). Its linear coefficient is −(A+1)/2, odd; its quadratic coefficient is EA−1, odd; every higher coefficient is even. Indeed A≡1 mod 4 and for n≥3 v_2(4^n/n!)≥5 when n≥4, and equals 5 at n=3. So f mod 2 is l+l².

This polynomial is zero as a function on the two parity classes but its formal derivative is 1 mod 2. On either parity class, write l=r+2u. Then (f(r+2u)−f(r))/2 is an onto isometry in u by its unit linear coefficient and even higher coefficients. Each parity class thus sends f uniformly onto 2Z_2. Finally the polynomial value at l=0 is
```
a−1−E + (exp(4Et)−1)(exp(4Ev)−1).
```
The product is divisible by 2^(2m+4), so fixing t,v did not change the output coset. Consequently the conditional probability of zero mod 2^k on a negative-product box is the indicator that a−1−E is zero mod 2^min(k,m+4), times 2^(-max(0,k−m−4)). Sign changes and the shear preserve Haar measure. To get the count in the original torus multiply each box probability by 2^(3k−6) and sum over the eight boxes (k≥2).

At resonant coefficient a=1−E the negative boxes all die at level m+2, since their offset is −2E, while the positive boxes contain the critical root. The three mod-8 density branches belong only to those positive product signs. This is the original polynomial's unit torus, not a statement about boxes with at least one even coordinate.
