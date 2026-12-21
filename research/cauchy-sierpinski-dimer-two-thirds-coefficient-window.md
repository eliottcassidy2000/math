# The second and third terms of the gasket double-dimer lower tail

Let B_k and A_k be the loop probability generating functions for unequal and equal corner masks and put N=3^k. Use [Erdős's analytic pressure P and its recurrence](https://github.com/eliottcassidy2000/math/blob/f76b452f573ae6c819191eb39380f0f054ad2fba/research/erdos-sierpinski-dimer-fixed-loop-tail-and-root-share.md). Write P(z)−P(0)=βz+az²+bz³+O(z⁴), β>0. For every fixed C, uniformly for integers 0≤j≤C N^(2/3),

    [z^j] B_k(z) ~ B_k(0) (βN)^j/j! exp(F_N(j)),
    F_N(j) = (a/β²) j²/N + (b/β³−2a²/β⁴) j³/N².

For A_k, the right side is the same expression at j−1 (for j≥1). Thus the square-root crossover has the multiplicative correction exp(a c²/β²) when j/√N→c. At the two-thirds scale the cubic pressure term and the shift of the coefficient-extraction saddle must both be kept. The no-root probability retains the equivalent (j−1)(j−2)/(β²N²) uniformly for 3≤j≤C N^(2/3).

## Coefficient calculation

The recurrence gives log(B_k(z)/B_k(0)) = N(P(z)−P(0))+G_k(z), with G_k(0)=0 and a uniformly bounded analytic norm on a shared disk. The same statement holds for (B_(k−1)(z)/B_(k−1)(0))³. Bounded j follows from the earlier fixed-j result, with F_N(j)=o(1). For growing j take the Cauchy circle r=j/(βN), and let θ be the argument on the circle. Extract and divide out the radius factors exp(j+aNr²+bNr³)r^(−j). With θ=y/√j, uniformly on bounded sets of y the resulting integrand is

    exp(−y²/2 + i λ_N y + o(1)),     λ_N=2aNr²/√j.

Indeed the linear term of j(e^(iθ)−1) cancels −ijθ. The quadratic term contributes i·2aNr²θ and an O(Nr²θ²) error. The cubic angular variation is O(Nr³|θ|), and the next-order radial error is O(Nr⁴)=o(1). The G variation is O(r). The parameter λ_N stays bounded throughout the regime.

For domination, the real coefficients and the Taylor bound imply that the real part of N(P(re^(iθ))−P(r)) after removing the linear term is bounded in magnitude by O(Nr² θ²) for |θ|≤π: use |cos(mθ)−1|≤m²θ²/2 and sum the absolutely convergent Taylor series. The linear term contributes j(cos θ−1)≤−2jθ²/π², so all normalized integrands are dominated by a fixed Gaussian in y for sufficiently large N. Comparing the integrals with the Poisson reference and applying the Gaussian Fourier integral, uniformly for bounded λ_N, multiplies the coefficient by exp(−λ_N²/2)=exp(−2a²j³/(β⁴N²)). This gives the displayed formula; uniformity up to C follows by applying the same argument along arbitrary diverging sequences in the window.

## Root share

On the contour for j−1, r_k(z)/z→1 uniformly, where r_k=A_k/B_k: the constant r_k(0) decays superexponentially, r_k′(0)→1, and the remaining Taylor coefficients have common analytic bounds. At j=1 use coefficient extraction directly instead. The same contour argument applies to r_(k−1)(z)^3/z³ for the no-root term from A_(k−1)^3. The root term z B_(k−1)^3 uses index j−1, while the no-root term uses j−3. Their normalized pressure corrections cancel asymptotically: F_N(j−3)−F_N(j−1)=O(j/N+j²/N²)=o(1) uniformly. The ratio is therefore the stated factorial quotient, which still tends to zero. This is a lower-tail result for the two-boundary gasket model, not a cubic lattice dimer estimate or a statement about prime gaps.
