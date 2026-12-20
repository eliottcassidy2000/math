# Even projection sharpens the nondyadic omission error in testing

In [Weil's all-offset Gaussian omission law](https://github.com/eliottcassidy2000/math/blob/3cdbf315c14d90f77992f9bf14bba521cdb3f5a5/research/gilbreath-omission-rate-all-offsets.md), write B for the nondyadic extra likelihood and B₀ for independent folding at the next dyadic size Q. Compare their testing TV after both are joined to the same independent paired likelihood A=exp(G−λ/2), G~N(0,λ), λ>0. The testing TV for B is at least that for B₀, and exceeds it by O_λ(Q^−2), improving the previous O_λ(Q^−3/2) error. Whenever j≥3Q/4 the bound improves to O_λ(Q^−3).

Indeed B₀ is exactly E[B | |G_1|,…,|G_Q|] for the independent lane Gaussians in B. Their signs are independent fair signs conditional on their absolute values, so each signed exponential averages to the same cosh, regardless of the flip code. Let f(b)=(1/2)E|bA−1|. This function is convex and has bounded second derivative on b≥0 by the lognormal formula f''(b)=p_A(1/b)/b³ (extend continuously at zero). Conditional Taylor expansion cancels the linear term at B₀ exactly, not merely the linear term at the constant 1. Hence

    0 ≤ E f(B)−E f(B₀) ≤ (sup f''/2) E(B−B₀)².

The first bound follows by conditional Jensen. Applying the prior orthogonal weight-enumerator formula gives O_λ(Q^−2). If j≥3Q/4, the dual prefix monomials depend only on the low log₂(Q/4) coordinates, so all dual patterns repeat four times. With v=2λ/Q and x=tanh(v)^4, the enumerator sum excluding zero is bounded by (1+x)^(Q/4)−1=O_λ(Q^−3), yielding the improvement. Dyadic j has exact equality. More generally, when the dual patterns repeat R≥4 times, the simple bound is (cosh v)^Q[(1+tanh(v)^R)^(Q/R)−1] for the squared norm.

This comparison is for testing with the paired Gaussian signal still present. It does not claim the same quadratic improvement for the raw erasure distance, nor for the actual sequence of primes.
