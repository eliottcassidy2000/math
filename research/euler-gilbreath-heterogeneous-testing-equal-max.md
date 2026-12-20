# Balanced lanes maximize the heterogeneous testing crossover

In [Weil's heterogeneous unequal-weight testing crossover](https://github.com/eliottcassidy2000/math/blob/d58886267419e14cd69a90a51aa771e63e99d381/research/gilbreath-unequal-weight-testing-crossover.md), the coefficient is K_H exp(mean(m_i)/3) mean(b_i). Equal orientation weights maximize it even allowing a different orientation bias at each lane. In fact
```
   exp(mean(m_i)/3) mean(b_i) ≤ 2^(−1/3) exp(−(1−mean(b_i))/15).
```
The constant 1/15 is not optimized.

To prove this, write y=|log(w/(1−w))|/4, b=sech(y), m=−log(2 cosh(2y))+2y tanh(y). We show m+log 2≤(14/5)(1−b) in every lane. If b≤3/4, this follows from m≤0 and log 2<7/10. Otherwise differentiate, using y sech²(y)≤tanh(y), which follows by differentiating tanh(y)−y sech²(y). With u=tanh(y), this gives
```
   m' ≤ 4u−2 tanh(2y) = 4u³/(1+u²).
```
Since b' = −bu, for b≥3/4 the ratio m'/(-b') is at most 4(7/16)/[(3/4)(1+7/16)]<14/5. Integrate starting at y=0, where m=−log 2 and b=1. The bound now holds in both ranges.

Averaging the lane inequality and using log(mean b)≤−(1−mean b) gives the claimed exponential penalty. It is strict unless all the weights are balanced. Thus mixing heterogeneous biases cannot use the threshold tilt to undo the local loss from imbalanced orientations.

This settles the optimization of the asymptotic crossover coefficient, not the exact finite testing ratio or a prime estimate.
