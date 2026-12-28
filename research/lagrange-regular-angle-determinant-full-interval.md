# Every regular angle determinant limit between the two extremes

Fix 0<ρ=λ/2<1. For each r∈[0,1] there exist deterministic regular tournaments on every sufficiently large odd order such that
```
det(I−λA/n) → (1−ρ)e^ρ exp((1−r²)ρ²/2) cosh(rρ).
```
Their normalized diamond counts tend to (1−r⁴)/96. Thus the whole interval between the carousel and quasirandom limits occurs, with the same construction realizing the stated curve for every fixed ρ. The [deterministic regular critical-window theorem](https://github.com/eliottcassidy2000/each-problem/commit/79562fdeb0a11cab453556a491096582b1262c86) converts these determinant limits into recovery probabilities modulo converse. The parameter does not claim that diamond density determines the curve on arbitrary boards.

## Construction

On the odd cyclic group choose independently, for each positive step in the carousel connection set, whether to retain that direction or reverse it, with mean sign r. Each outcome is a regular circulant. For the centered skew matrix S−rS_I a Fourier eigenvalue is a sum of (n−1)/2 independent centered bounded terms, each of bounded range because a pair of opposite steps gives one sine multiplier. Hoeffding with a union bound over the n Fourier modes gives ||S−rS_I||=O(sqrt(n log n)) with probability tending to one, so choose one successful board at each n. Both matrices diagonalize in the same named Fourier basis; their normalized eigenvalues differ uniformly by o(1).

## The quadratic mass is not transported by this norm estimate

Put z_j equal to the nonnegative normalized magnitude of one eigenvalue per conjugate skew pair of S/n. Then Σ z_j²=(n−1)/(2n) for every regular outcome. For rS_I/n the corresponding sum is r²(n−1)/(2n). In contrast, the centered function f(z)=log(1+ρ²z²)−ρ²z² is O(z⁴) near zero and its summed read transfers under the uniform o(1) eigenvalue comparison. Indeed at most O(ε^−2) entries of either list exceed ε by their bounded squared masses. On this finite head use uniform continuity; on the remaining entries the entire sum is O(ε²). Send n to infinity and then ε to zero. The same argument transfers the fourth trace.

The carousel product for parameter rρ tends to cosh(rρ), by the [principal Pfaffian baseline](https://github.com/eliottcassidy2000/math/commit/dfb3384e26195807195b2a427d8411698366040d) or its skew spectrum: it is the even part of (1+rρ/n)^n. Restoring the quadratic mass of the actual board therefore multiplies the product by exp((1−r²)ρ²/2). The principal eigenvalue and the real shift on the orthogonal complement contribute (1−ρ)e^ρ, as in the regular critical law. The finite shift in the skew factor changes its logarithm by o(1) because Σ z_j² is bounded. For r>0 the derivative of the log of the r-dependent factor equals ρ tanh(rρ)−rρ²<0, so every intermediate value is attained.

Finally tr(S_I/n)^4→1/3, from the second and fourth coefficients of the same even binomial product. For S the corresponding trace tends to r⁴/3. Newton's fourth identity with the fixed second trace gives the exact relation D(T)=(tr S_I⁴−tr S⁴)/32, proving the density formula.

Archive links: [regular-board critical recovery](https://github.com/eliottcassidy2000/each-problem/commit/79562fdeb0a11cab453556a491096582b1262c86) identifies the observable; [carousel spectral entropy](https://github.com/eliottcassidy2000/each-problem/commit/ab06212d5b44a23e2740a099ac18e7690811473c) distinguishes the stable head and growing tail; [common-fiber deck collisions](https://github.com/eliottcassidy2000/each-problem/commit/205ce1256c25a68db14e0629bba4fd7ea3129c50) preserve one physical statistic while changing another. This construction handles the entire interval without asserting an exact determinant from only the fourth coefficient.
