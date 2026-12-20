# The CRT crossover resolves the cubic moment and the square of the quadratic moment

At length 23, write x_p=1/(p−27), M_j=Σ x_p^j, L=log(1+sqrt(2)), and

    g(s)=−1+4 exp(−s)−4 exp(−2s)+exp(−4s).

The [single-crossing law](https://github.com/eliottcassidy2000/math/blob/4af5eebc112d51f63267bdb85d82ff6b7aee8771/research/gilbreath-carrier-crt-single-crossing.md) gives the first M₂ correction to the reciprocal-mass cutoff. The next two terms separate banks with the same M₁ and M₂. Uniformly for max x_p→0 in a fixed sufficiently small neighborhood of L, the normalized 32-minus-30 advantage has the sign of g′(L) times

    M₁ − L − a M₂ − b M₃ − c M₂² + O(M₄),

where the statement means an additive O(M₄) uncertainty inside the sign test, and

    a = g″(L)/(2g′(L))                                           =  0.76776695…
    b = −g‴(L)/(3g′(L))                                          =  1.61641413…
    c = −[g″(L)a²/2 − g‴(L)a/2 + g⁽⁴⁾(L)/8]/g′(L)             = −2.87001938….

The exact coefficients are in Q(sqrt(2)), by substituting exp(−L)=sqrt(2)−1 into the derivative formulas. This does not assume that any discrete bank attains a tie. The O(M₄) bound can be made uniform over the number and order of the primes.

## Proof

The exact marked product has P_j=∏(1−j x_p), with coefficients (−1,4,−4,0,1) for j=0,…,4. Expanding its logarithms through degree three and then the exponentials gives, with s=M₁,

    G = g(s) − (M₂/2)g″(s) + (M₃/3)g‴(s) + (M₂²/8)g⁽⁴⁾(s) + O(M₄).

In a compact s-interval, the omitted products are controlled by M₂M₃≤M₁M₄ and M₂³≤M₁²M₄, using interpolation of the power sums; higher log terms are bounded by a constant times M₄ because max x_p tends to zero. Call the displayed smooth function without its error F(s). For small M₂,M₃ it is strictly decreasing on a fixed neighborhood of L, since g′(L)<0 and F′ is uniformly close to g′ there. Plugging s=L+aM₂+bM₃+cM₂² into F and equating the coefficients of M₂, M₃ and M₂² gives exactly the three formulas above. The remaining error is O(M₄) by the same moment inequalities and Taylor expansion about L. The mean-value theorem writes F(s) as a strictly negative factor, bounded away from zero, times the difference of s from this approximate root, with O(M₄) additive error. This proves the sign statement even when |s−L| is larger than M₂ in the indicated neighborhood.

In particular the cubic moment by itself tilts the crossover upward, while the quadratic self-interaction tilts it downward. They encode distinct features of how reciprocal mass is distributed across primes. The calculation is about wheel phases, not prime starts or the unrestricted Gilbreath conjecture.
