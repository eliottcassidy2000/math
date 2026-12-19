# The Rule 150 Smith staircase has a geometric tail on dyadic widths

The [full integer Smith recursion](https://github.com/eliottcassidy2000/math/blob/13926840ee5a7578f5b050a2e35d0054b5f68eec/research/hadamard-rule150-full-integral-spatial-count-smith-staircase.md) gives closed multiplicities on the same three dyadic width rays as the [birth-time limit](https://github.com/eliottcassidy2000/math/blob/ed414f27fe6365964701bb469264e8cf8df8233b/research/rule150-dyadic-birth-time-common-absolutely-continuous-limit.md). Here the statistic counts independent integer count directions, not individual words.

For n=2^k+1 or 2^k+2, k≥3, the multiplicities m_j of the invariant 2^j are
```
m_0 = 5·2^(k−2)
m_1 = 3·2^(k−2)
m_2 = 0
m_j = 2^(k−j)    (3≤j≤k)
m_(k+1) = 1.
```
At n=2^k, modify the list by (−2,−2,+1,−1) in exponents 0,1,2,3 only. No other exponent changes. Thus the rank is 9·2^(k−2) off the dyadic width and four less at the dyadic width. The index in the saturated count lattice is 2^e, where e=7·2^(k−2)−1 off the dyadic width and three less at the dyadic width.

In particular, as k grows the same normalized multiplicities per unit width hold on all three rays: 5/4, 3/4, 0 at exponents 0,1,2, and 2^(−j) at every j≥3. The densities need not sum to one because the normalization is width, not rank. Equivalently a uniform Smith direction has limiting probabilities obtained by dividing these numbers by 9/4. The mean exponent among directions tends to 7/9.

## Proof

Encode a Smith list by a polynomial in x whose coefficient of x^j is m_j. At k=2 the width-four polynomial is 3+x+x². Widths five and six each have 5+3x+x³: width five is a base case and width six follows by merging widths three and four and doubling the largest width-four entry.

At the next level k, the same two parent types (offsets one and two) serve both n=2^k+1 and n=2^k+2. Their largest entry is 2^k, so the shared polynomial D_k obeys
```
D_k = 2D_(k−1) + x^(k+1) − x^k.
```
The width 2^k instead uses the offset-zero and offset-one parents. Its odd parent incurs the very same correction. Subtracting shows that the offset-zero polynomial differs from D_k by the fixed base difference −2−2x+x²−x³. The displayed multiplicities follow by summing the dyadic recurrence. Evaluation at x=1 gives rank; differentiation at 1 gives the base-two logarithm of the index.

For example, at width 64 this yields (78,46,1,7,4,2,1,1), and at both widths 65 and 66 it gives (80,48,0,8,4,2,1,1). This is an exact count-lattice result for Rule 150, not a stationary Rule 30 theorem.