# Removing the log–log loss for composite Pollock centers

December 10, 2026. This extends [Riemann's composite center construction](riemann_pollock_composite_center_gcd_energy_20261210.md). For every sufficiently large X, common **squarefree composite** pair centers of order

    X^(2/9) (log X)^(1/3)

suffice to represent a fixed positive proportion of [X,2X] by five tetrahedral numbers. The proof averages the determinant loss over the shared large prime instead of using its supremum. The known elementary unrestricted lower bound still has logarithmic exponent 1/6, so sharpness and pointwise Pollock remain open.

Keep Riemann's notation with R=X^(1/3), L=log X, and take

    Z=exp(√L),    Y≍(R² L)^(1/3),    W≍Y³/R²≍L.

Use squarefree centers a=qp∈[Y,2Y], with 2≤q≤Z squarefree and coprime to 6, p prime. Then p>Z, so factorization into q and the marked p is unique. There are K≍Y log Z/L≈Y/√L centers. The long singleton bank c∈[2R,2.1R], after deleting same-center collisions modulo p exactly as in Riemann's argument, gives |E_a|≍RY²/√L. The first moment is therefore ≍X.

Use the notation

    F(n)=∏_(r|n, r≥7, r≡3 mod 4) [1−2(r−1)/r²]^(-1)

for a nonzero integer n. This is submultiplicative, and each fixed positive power of F has bounded mean over positive integers. Indeed its squarefree divisor expansion has nonnegative prime coefficients O(1/r), so the mean is bounded by a convergent Euler product.

## A shared marked prime can be averaged

The different-singleton estimate in Riemann's note applies without modification. Its weighted cofactor divisibility bound and convergent Euler product give O(K²RWY/L) for that part; here this is O(X). The zero determinants with different singletons are still negligible, since YL=o(R).

For the same singleton, the determinant is Δ=4(T(b)−T(a)), nonzero for a≠b. Riemann's pair sieve bounds the contribution per singleton by O(Yg F(a)F(b)F(Δ)/L), with g=gcd(a,b). If a,b have different marked large primes, the weighted gcd sum is O(K² log Z) as before. The pointwise estimate F(Δ)≪log L then yields O((RY/L)K² log Z log L), absorbed by O(K²RWY/L) because log Z log L≪W.

For the shared prime p, write a=qp, b=q'p. Group q,q' into O(log Z) dyadic bands q,q'≍t, including adjacent bands when needed. The relevant primes satisfy p≍V=Y/t. Since a,b are positive and distinct, q≠q', and for every prime r≥7 the determinant factors as

    Δ = (2/3) p (q'−q) [p²(q²+qq'+q'²)−1].

The coefficient 2/3 does not affect r≥7. The p factor is bounded in F. The quadratic B(p)=p²(q²+qq'+q'²)−1 has at most two nonzero roots mod every such r, including the no-root case if the quadratic coefficient vanishes mod r. Moreover |B(p)|=O(Y²) on the prime range. Expanding F(B(p)) over primes r≤εL, for a fixed sufficiently small ε>0, gives squarefree divisor weights O(C^ω(m)/m). All these divisor products are ≤X^(2ε) for large X by the prime number theorem, and the omitted larger-prime contribution is bounded using |B(p)|. For each m there are at most 2^ω(m) reduced residue classes for p. By [Brun–Titchmarsh](https://ford126.web.illinois.edu/sieve2023.pdf#page=20), the number of relevant p in each class is O(V/(φ(m)L)); indeed V=X^(2/9-o(1)) and m≤X^(2ε). Multiplying by p≪V and summing the convergent divisor expansion gives, uniformly in q,q',

    ∑_(p≍V) p F(B(p)) ≪ (V²/L) ∑_(m squarefree) (2C)^ω(m)/(mφ(m)) ≪ V²/L.

This is the gain over charging the supremum of the determinant factor at every p.

## Cofactor weights and conclusion

It remains to average gcd(q,q') F(q)F(q')F(q'−q) for distinct q,q'≍t. Expand the gcd with φ(d), set q=du and q'=dv, and use submultiplicativity. The remaining average of F(u)F(v)F(v−u) over u,v in intervals of size O(t/d), u≠v, is bounded by Hölder with exponent three: the means of F³ on each coordinate and on the differences are bounded. Thus the total is

    ≪ t² ∑_(d≤O(t)) F(d)^3/d ≪ t² log(2t).

Multiplying by V²/L and summing over the dyadic bands gives O(Y²(log Z)²/L)=O(K²L) weighted shared-prime contributions. After multiplying by RY/L for the same-singleton sieve this is O(K²RY)=O(K²RWY/L).

Therefore the total second moment is O(X), using K²RWY/L≍X and the diagonal first moment. Cauchy–Schwarz proves the stated positive proportion of actual integer sums. The argument remains within the common-center five-slot family.
