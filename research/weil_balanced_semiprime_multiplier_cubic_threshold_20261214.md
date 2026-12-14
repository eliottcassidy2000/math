# The X^(1/3) multiplier threshold is sharp on balanced semiprimes

**Unconditional, density-one on balanced semiprimes, not on the fold-selected hot labels.** Let c,C be fixed with 0<c<1<C. Consider n=qr in [X,2X] with prime factors q≤r and c sqrt(X)≤q≤r≤C sqrt(X). A first-center certificate at multiplier k tests a=ceil(sqrt(kn)), then accepts a square a²−kn=b² only if gcd(n,a−b) or gcd(n,a+b) is proper. For every fixed epsilon>0, almost none of these semiprimes have a certificate with k≤X^(1/3−epsilon), and almost all have one with k≤X^(1/3+epsilon). Constants c,C can be arbitrary as above with products occupying a nonempty interval inside [X,2X].

The lower side follows immediately from the [thin square-strip count](https://github.com/eliottcassidy2000/math/blob/515b09487b2b2f370528f83673457edef2dfe068/research/weil_gilbreath_multiplier_square_strip_count_20261214.md) and the lower count ≫ X/log² X, obtained simply by taking both factors in a fixed short relative interval above sqrt(X). Repeated prime factors make up a vanishing fraction. This argument counts all possible first-center hits, so it includes even those that fail the proper-gcd test.

## Upper side: discard only short-denominator neighborhoods

Take a positive integer B with B growing and B=o(sqrt(X)). For rho=r/q, Dirichlet's pigeonhole argument gives integers u,v with 1≤v≤B and |v rho−u|≤1/B. For large B one has u comparable to v, since rho lies in a fixed compact interval of positive numbers. Put k=4uv and let a=uq+vr, b=|uq−vr|. Then a²−b²=kn and
```
b ≤ C sqrt(X)/B,    a ≫ v sqrt(X).
```
Consequently b²<2a−1 once v≥T=A sqrt(X)/B² for a sufficiently large fixed A. The strict inequality means a is exactly ceil(sqrt(kn)); doubling the proposed split avoids any parity assumption. Also u,v<q≤r for large X. If q<r, neither a−b nor a+b can absorb both primes of n, so the gcd test succeeds. If q=r, both halves contain q but neither contains q² for large X, since q is odd and u,v<q.

It remains to count the exceptions: failure implies there is a Dirichlet approximant with v<T, so rho is in an interval of radius 1/(vB) about some u/v. For each v there are O(v) relevant u. For each potential integer q (ignore primality), each interval contains at most O(sqrt(X)/(vB)+1) possible integers r. Thus at most
```
O(X T/B + sqrt(X) T²)
 = O(X^(3/2)/B³ + X^(3/2)/B⁴)
```
pairs can fail if T≥1; if T<1 there are no exceptional pairs. The upper multiplier is at most a constant times B². Take B=floor(X^(1/6+delta)) with 0<delta<min(epsilon/2,1/12). The exceptional count is power-saving relative to X/log² X. In fact B=X^(1/6)(log X)^t with any fixed t>2/3 already suffices, with K=O(X^(1/3)(log X)^(2t)). On the lower side K=X^(1/3)/(log X)^t with t>4 still misses almost all by the previous count.

## What the bridge does and does not transport

The [complete rank-window stopping rule](https://github.com/eliottcassidy2000/math/blob/066629e0c764108a473969451b0e9459789852c9/research/gilbreath_full_history_rank_square_hybrid_3_probe_census_20261214.md) explains why balanced or almost-balanced semiprimes are relevant after sufficient physical screening. It does not show that the fold-selected population has the same ratio distribution as all semiprimes. The covering proof bounds the *largest multiplier needed after allowing every multiplier below the cutoff*, not the cost to discover the multiplier without the factors. It does not prove that a short fixed list of multipliers suffices, nor require testing an unrestricted nearby Fermat center.

Archive correspondences: [Chan–Pak's twin seam](https://github.com/eliottcassidy2000/math/blob/a2af0558dd38d2f20b62305e5406a3c0fba0f339/05-knowledge/results/chanpak_changed_contacts_20261117/TWIN_SEAM.md) keeps midpoint and displacement distinct; [the two-scale book modulus](https://github.com/eliottcassidy2000/math/commit/34e8fb7c33fcc0403456a30ab82efd756626f0a1) suggests retaining both lattice mesh and width in the exception count; [the normalized Haar clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d4a3e92f9c7b3bb5b04f7fe9cb405e6605a6e0ad/abstract-concepts/frobenius-clock-monomial-rails-and-seed-lifetimes.md) gives the analogous discipline of keeping the height of a lift separate from merely passing its first local test. Only the explicit metric and counting argument is used here.
