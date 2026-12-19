# A Farey winner law with identical Gaussian pair marginals

Pairwise independent Gaussian scores can give one named winner a quota asymptotically larger than the independent value by a logarithmic factor. In an explicit n-column construction its quota is
```
(1/(2ζ(2))) log(n−1)/(n−1) + O(1/n).
```
This is an attained asymptotic in one model, not an upper bound for the full quota region.

Let U,V be independent uniform on [0,1) and form X_i={U+iV}, i=0,…,m, with m=n−1. Every pair is independent uniform: the torus homomorphism (U,V)↦(U+iV,U+jV) is surjective for i≠j, because its integer matrix has nonzero determinant. Applying Φ⁻¹ gives exactly independent standard-Gaussian pair laws, with every comparison unchanged. Conditioned on V=x away from finitely many rational endpoints, X_0 beats X_i iff U≥1−{ix}. Thus the named quota is exactly ∫₀¹ min_(1≤i≤m){ix} dx.

On the interval between adjacent fractions a/b<c/d in the Farey sequence of order m, the minimum is b x−a. To see this, for any i≤m write (floor(ix),i)=r(a,b)+s(c,d), with integers r,s; the adjacent Farey vectors form a unimodular basis. Since floor(ix)/i≤a/b (there is no allowed fraction between a/b and x), s≤0. Since i>0, r≥1. The quantity ix−floor(ix)=r(bx−a)+s(dx−c) is at least bx−a because dx−c<0. The index b attains that bound. The interval length is 1/(bd), so it contributes 1/(2bd²). Hence the exact finite formula is
```
s_0 = (1/2) Σ_(1≤d≤m) d^(−2)
                  Σ_(m−d<b≤m, gcd(b,d)=1) 1/b.
```
The inner range is exactly the predecessor denominator condition: b+d>m and the adjacent determinant is one. Conversely any such b,d coprime determines the unique adjacent pair with those denominators, including the (1,1) case at m=1.

For d≤m/2 the inner sum is φ(d)/m+O(dφ(d)/m²), whose weighted total error is O(1/m). The contribution for d>m/2 is O(1/m), since d^(−2)≤4/m² and for each b the range m−d<b permits at most b values of d. Finally Σ_(d≤x)φ(d)/d²=(1/ζ(2))log x+O(1), obtained by expanding φ(d)/d=Σ_(k|d)μ(k)/k and summing the harmonic series; Σ log(k)/k² converges. This proves the claim.

For general pairwise independent scores an elementary complementary upper bound is O(1/√n): for 0<t<1, a win at U≤t forces all m rivals below t. Their count above t has mean m(1−t) and variance m t(1−t). The one-sided variance bound gives s_0≤1−t+t/[m(1−t)+t], and take 1−t=m^(−1/2). The exact many-column order between this bound and the Farey construction remains open here. This construction concerns the same random rank-one tournament comparison as the [three-column quota triangle](./absolute-shtuka-gaussian-pair-data-sharp-three-column-quota-region.md); it is not an arithmetic gluing assertion.
