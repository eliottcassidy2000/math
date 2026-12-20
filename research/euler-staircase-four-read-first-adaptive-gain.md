# The fourth staircase read is the first to reward mixed-parity feedback

Stay in an o(m)-wide window around a fixed bulk point x∈(0,1), and compare fair binomial time with log-odds λ/m. In units of W|λ|/m, where W=2x/(π√(1−x²)), the best fixed bank of at most four named bits has leading small-bias TV slope **1/2+4/π²**, exactly the fixed adjacent triple's slope. A four-read feedback strategy reaches **3/8+20/(3π²)**, about 1.050 instead of 0.905. This is a strict adaptivity gap; the adaptive coefficient is a lower bound, not asserted optimal. [Three reads had no gap](https://github.com/eliottcassidy2000/math/blob/21521436ac2fb4a0a925a1dcba837f4674ab1a6f/research/gilbreath-staircase-three-mixed-adaptive-optimum.md).

## Fair derivatives on four names

Use A and I for active and inactive, and normalize the raw density derivative relative to uniform occupation signs by W. Its singleton terms are the sum of active signs. For every AAI triple with signs y_a,y_b,z_j it has the term −h_abj y_a y_b z_j, where, after making active amplitudes positive,
```
b_aj = 2/[π(a−j)] + o(1),    h_abj = (b_aj−b_bj)² + o(1).
```
This is uniform for names in the specified window, by the [Wronskian estimate](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md), up to a common sign per inactive column which cancels in h. There are no other first-order terms: cofactor expansion of an inclusion-sign determinant leaves one fewer active row and column, and the remaining off-diagonal bipartite matrix has zero determinant unless the two counts match. With at most four sites this permits only the singleton and AAI. The coefficient of TV is half the uniform average absolute raw derivative, including for adaptive leaves. Uniform second-order error O_x(λ²/m) follows from the same bounded-size oscillator argument as for three reads.

## Optimize the fixed bank

Below write B=2/π and discard uniform o(1). With four A's the raw average is 3/2; with at most one A it is at most 1.

* Two A's, two I's: set Z=h_1 z_1+h_2 z_2. The raw average is (E max(2,|Z|)+E|Z|)/2. Since M=2K−I is a contraction, its cross block applied to the vector (1,−1) has squared norm at most 2, so h_1+h_2≤2. Also E|Z|=max(h_1,h_2)≤4B². The raw average is at most 1+2B².
* Three A's, one I: sort the three column entries and call their consecutive gaps d,e≥0. For unanimous active signs, the absolute derivative averaged over the inactive sign is 3, since Σ_(a<b)(b_a−b_b)²≤3Σ_a b_a²≤3 by contraction. For the other three active sign patterns up to simultaneous reversal, the corresponding averages are max(1,2de), max(1,2d(d+e)), max(1,2e(d+e)). Here 2de≤2B²<1. The last two arguments sum to at most 8B² and each is at most (16/3)B²: if both extrema ±B are present, the middle entry has absolute value ≤B/3, since only the two unit-distance neighbors supply extremes. If either extreme is absent, the full spread is at most 4B/3. Since 2 and 1+(16/3)B² are both below 8B², the raw average is at most (3+1+8B²)/4=1+2B².

Divide by two. The adjacent AIA triple attains this upper bound, or one can add an inactive fourth name whose distance to the triple tends to infinity inside a growing sublinear window.

## A feedback witness using a small, explicit stencil

Read the active sites −2 and 0 (indices relative to a bulk active site).
* If their signs disagree, read the inactive site −1 and stop. Its conditional uniform-average absolute raw derivative is 4B²=16/π².
* If they agree, read the active site −4. If all three signs agree, stop with absolute derivative 3. If only −4 disagrees, read the inactive site −3. Its three cross entries at −4,−2,0 are −B,+B,+B/3. With −4 the lone opposite sign, the third-order coefficient has magnitude 2(2B)(4B/3)=(16/3)B²=64/(3π²). Averaging |±1±(16/3)B²| over the last sign gives (16/3)B², which exceeds 1.

The first two signs disagree on half of the uniform counting branches (not necessarily on half of the actual probability; these are raw density derivatives). Half the total uniform raw average is
```
(1/2)[(1/2)(16/π²) + (1/4)·3 + (1/4)(64/(3π²))]
  = 3/8+20/(3π²).
```
The gain is specific to feedback within the same bulk location: the branch decides whether to read an inactive separator now or move one active name out before closing a three-point test. No inference about arbitrary growing mixed banks, consecutive primes, or Gilbreath's conjecture follows.
