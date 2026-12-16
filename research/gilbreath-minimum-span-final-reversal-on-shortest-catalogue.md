# The unique minimum-span integer catalogue with a final reversal

For d≥3, use exactly d+1 increasing integer labels. Require every signed difference below order d to be strictly positive, and the sole order-d difference to be negative. This forces a reversal only at the final comparison. The least diameter is **2^d+d−3**, attained by a unique catalogue up to translation. The prior [sharp deletion barrier](gilbreath-mixed-orientation-deletion-barrier-sharp-d-plus-two.md) explains why d+1 is the last possible catalogue length when requiring strict orientation under arbitrary deletion. The optimization here is conditional on the reversal being at the final order; it does not rule out cheaper catalogues with a different mixed word.

Set x_0=0, n_t=Δ^t x_0, so n_1,...,n_(d−1)≥1 and n_d≤−1. Positivity of the last order-(d−1) entry forces n_(d−1)+n_d≥1. Therefore n_(d−1)≥2, and
```
x_d = sum_(t=1)^(d−2) binom(d,t)n_t + d*n_(d−1)+n_d
    ≥ (2^d−d−2) + (d−1)*n_(d−1)+1
    ≥ 2^d+d−3.
```
Every coefficient is strictly positive in the lower bound, so equality forces n_1=...=n_(d−2)=1, n_(d−1)=2 and n_d=−1. These Newton coordinates do meet all the neglected positivity constraints. In an order-r row with r<d the negative Newton term is absent until the final location i=d−r, where the positive n_(d−1)=2 is multiplied by binom(i,i−1)=i and the negative term is exactly −1. The resulting last entry remains positive. At all earlier entries every active Newton coefficient is nonnegative and the constant in that row is positive.

Explicitly the labels before the last two are x_i=2^i−1 for 0≤i≤d−2, followed by x_(d−1)=2^(d−1) and x_d=2^d+d−3. Examples are (0,1,4,8) at depth 3 and (0,1,3,8,17) at depth 4. Reflection gives the corresponding all-down prefix followed by an up reversal. A common residue spacing unit multiplies the optimum by that unit. This is an integer catalogue result, not a claim that the minimal labels can be realized by consecutive primes.
