# The second constant of the Haar Pell tail

Fix m≥4. Extend [Hadamard's leading Haar-unit tail](https://github.com/eliottcassidy2000/math/blob/066588dda45d9d12321e466c2c3a3fa1577d0307/research/erdos_straus_pell_haar_unit_euler_factor_23_20261214.md). For primes p not dividing m let r_p count roots of F(x)=x(x+1)(x+2)−1 modulo p, and set
$$
C_m=\prod_{p\nmid m}(1+r_p/p^2),\qquad
L_m=\sum_{p\nmid m}\frac{r_p\log p}{(p-1)(p^2+r_p)}.
$$
Both converge absolutely. The expected number of nonordinary double rows above K on Haar units is
$$
\frac{C_m}{2m^{8/3}K^{2/3}}
\left[\frac{\log K-5\log m}{3}+2\gamma+\frac12+2L_m\right]
+O_{m,\epsilon}(K^{-4/5+\epsilon}).
$$
For Haar on all profinite integers take C_m=1 and L_m=0. Thus beyond leading order the unit-versus-integer difference is not a constant multiple: there is a strictly positive additional term proportional to L_m (there are primes not dividing m with r_p>0, by the existence of infinitely many prime divisors of the nonconstant polynomial F).

## Arithmetic source of the new term

Write f(n)=F(m²n). Expand f(n)/φ(f(n)) as the sum of μ²(d)/φ(d) over d|f(n). Only unit classes modulo d can occur. On any unit class e modulo d, the divisor hyperbola gives, uniformly for 1≤d≤√T,
$$
\sum_{\substack{n\le T\\n\equiv e\bmod d}}\tau(n)=
\frac{\phi(d)}{d^2}T\left[\log T+2\gamma-1+
 2\sum_{p\mid d}\frac{\log p}{p-1}\right]+O(\sqrt T\,\tau(d)).
$$
Indeed, for each u≤√T coprime to d the second divisor lies in one progression. Subtract the rectangle with both divisors ≤√T, whose main term is φ(d)T/d². The remaining harmonic sum equals
$$
\frac{\phi(d)}{d}\left[\log \sqrt T+\gamma+
\sum_{p\mid d}\frac{\log p}{p-1}\right]+O(\tau(d)/\sqrt T),
$$
by expanding coprimality with the Möbius function; every divisor of d is at most √T. Specifically the shift comes from −Σ_{l|d} μ(l)log(l)/l, so its sign is positive.

For d≤√T, sum the hyperbola errors against r(d)/φ(d), where r is the squarefree multiplicative root count. The total is O_ε(T^(1/2+ε)) using elementary divisor bounds. For d>√T each n contributes at most τ(f(n)) max_{d>√T} 1/φ(d), before the factor τ(n), so the total is again O_(m,ε)(T^(1/2+ε)). Extending the convergent main series past √T costs at most this much. Hence
$$
\sum_{n\le T}\tau(n)\frac{f(n)}{\phi(f(n))}
=C_mT\log T+C_m(2\gamma-1+2L_m)T+O_{m,\epsilon}(T^{1/2+\epsilon}).
$$
The marked prime p appears in the squarefree root product with weight (r_p/p²)/(1+r_p/p²), giving the exact sum L_m.

## Return to the Pell row

The first nonordinary row is Y=m n(1+m²n)(2+m²n), whose seed cutoff is t=(K/m⁵)^(1/3)+O_m(1). In the tail, replace 1/f(n) by 1/(m⁶n³) with error O_(m,ε)(t^(−3+ε)); the bounded cutoff shift has the same cost. Partial summation of the last displayed mean gives the cubic tail above with error O_(m,ε)(t^(−5/2+ε)). All higher odd rungs contribute O_(m,ε)(K^(−4/5+ε)) by the [count of their named classes](https://github.com/eliottcassidy2000/math/blob/97753e287dbb4c4f710c622c9e604ab86ae44d88/research/erdos_straus_extra_double_classes_asymptotic_20261214.md). No independence of rows is used.

This sharpens a distributional tail constant, not Erdős–Straus existence. The [transfer to primes](https://github.com/eliottcassidy2000/math/commit/fd43205b67f50cb0d5a20bd5d82a1eacadef43f8) gives convergence and a uniform tail bound; the two-term formula here is for Haar measure, not a uniform two-term prime asymptotic in both cutoffs.
