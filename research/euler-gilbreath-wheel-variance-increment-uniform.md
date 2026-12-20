# The variance price of one more prime is uniform in the existing wheel

The [whole-wheel random divisor law](https://github.com/eliottcassidy2000/math/blob/bf5e8c1160427f47426a6531f1d06faaa3504b16/research/gilbreath-wheel-primorial-variance-random-divisor.md) and the [single-prime jump law](https://github.com/eliottcassidy2000/math/blob/81c4b3c4b55b61acf79423752c872454ad5bebed/research/gilbreath-wheel-single-prime-refinement-rare-jump-law.md) imply a stronger uniform statement. Let V(R) be the variance over length residues in the wheel model, let K=ζ(2)−1, and take a prime p not dividing a squarefree R. Then

    V(Rp)−V(R) = (R/φ(R)) K/(p−1)
                 − (log p)²/(p−1)² + O(log(2p)/p²).

The implied constant is absolute, even if R grows arbitrarily with p. By exact conditional centering, the left-hand side is also the mean squared change when the new residue is read. This is a wheel-model variance, not a prime-gap statistic.

## Endpoint quadrature determines the sign of the correction

Take F(t)=|−log(1−exp(2πit))−exp(2πit)|² and G(d)=Σ_(1≤j<d) F(j/d), with integral K. The grid discrepancy E(d)=G(d)−dK obeys

    E(d) = −log² d + O(log(2d)).

Indeed F(t) has leading log² t at zero and log²(1−t) at one. Subtract both. The remainder is O(1+|log t|+|log(1−t)|), with derivative O(1/t+1/(1−t)); these estimates follow by expanding 1−exp(2πit) at zero and using reflection at one. On the interior grid the total variation of the remainder is O(log d), and omitting the two end cells from the integral also costs O(log d) after multiplication by d.

For f(t)=log² t and h=1/d, the composite trapezoid rule on [h,1] gives

    Σ_(1≤j<d) f(j/d) − d∫₀¹ f(t)dt
       = (1/2) f(h) − d∫₀ʰ f(t)dt + O(h∫ₕ¹ |f''(t)|dt)
       = −(1/2) log² d + O(log(2d)).

Here f(1)=0, and the last error is O(log d). The reflected singularity contributes the other half. This proves the grid estimate, including its leading sign.

## Insert one prime into the tilted divisor

In the above random-divisor law, the correction to V(R) is E[E(D)], where the primes of D are independently selected from R with probabilities 1/(r−1)². Adding p replaces D by pD with probability 1/(p−1)² and leaves it alone otherwise. The main term changes by (R/φ(R))K/(p−1), and the exact change of the correction is

    E[E(pD)−E(D)]/(p−1)².

The endpoint estimate makes its numerator −log² p + O(log(2p)), because E[log D] is bounded absolutely by Σ_(r prime) log r/(r−1)². Thus the signed correction and its error are uniform in the entire pre-existing register. In particular the variance increment has the same negative second term even when many other primes were read first. This separates the growing main-term budget from the summable singularity debt.
