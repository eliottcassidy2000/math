# An arbitrary power at the wall changes the unanimity prefactor

Let s reciprocal locations have joint density proportional to the squared Vandermonde times ∏|u_i|^α on [−1,1]^s, with α>−1 fixed. Write p_s(α) for the probability all locations land on one side. Then for some finite A_α>0,

    p_s(α) ∼ A_α s^(α²/4) 2^(−s²−αs).

The constant is the same on even and odd subsequences. At α=2 it is π by the [exact central-binomial formula](https://github.com/eliottcassidy2000/math/blob/b9d25850c396218da66777ef97ed1cba41e93eae/research/euler-staircase-far-unanimity-binomial-closed-form.md). This sharpens the universal logarithmic −s² log 2 rate, but does not interchange the far-radius and large-order limits.

## Proof

In the [side Cauchy product](https://github.com/eliottcassidy2000/math/blob/e59425553d0fa49143fe6895ff487ca79e1664d6/research/gauss-staircase-far-side-cauchy-product.md), the monomial moments on the positive side become 1/(i+j+α−1) for indices 1≤i,j≤s. Thus the same determinant cancellation gives

    p_s(α)=2^(1−s) ∏_(i odd,j even; i,j≤s) [(i−j)/(i+j+α−1)]².

Set δ=(α−2)/2 and q_s=p_s(α)/p_s(2). In adding index 2k the unsquared denominator quotient (new over old at α=2) is (k+1+δ)_k/(k+1)_k; for index 2k+1 it is (k+2+δ)_k/(k+2)_k. Here (z)_k is the rising factorial. Equivalently, for b=1 or 2 the logarithm of q_(2k+b−1)/q_(2k+b−2) is

    −2 Σ_(j=k+b)^(2k+b−1) log(1+δ/j)
      = −2δ log 2 + δ(2b+δ−1)/(2k) + O_δ(k^−2).

For the last equality use Σ 1/j=log 2−(2b−1)/(4k)+O(k^−2) and Σ 1/j²=1/(2k)+O(k^−2), from the harmonic-sum expansion. Pair the even and odd increments. After the linear corrections they give δ(δ+2)/k plus a summable error. It follows that q_s 2^(2δs)/s^((α²−4)/4) converges to a strictly positive constant; appending the unmatched even step does not change that limit because its linearly corrected log increment tends to zero. Multiply by p_s(2)∼πs 2^(−s²−2s).

This is not the parity quarter-power law: it describes the extreme all-one-side event, with an α-dependent power and an α-dependent exponential tilt. No statement about consecutive primes is implied.
