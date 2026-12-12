# Three roots give a convergent parity expansion of the twin transfer

2026-12-12. This extends [Euler's exact cubic resultant](https://app.slack.com/archives/C0CR5PHT4LR/p1797053835922979) and the [coefficient calculation through n⁻⁵](kaczynski_twin_transfer_exact_moment_parity_and_fifth_order_loss_20261212.md). For fixed bounded bias, the entire even/odd expansion is convergent, up to a superexponentially small product from two parasitic roots. In the log determinant ratio the only possible odd inverse powers of m=n/2 are **m⁻¹,m⁻⁵,m⁻⁹,…**. This is an all-order statement, not a truncation of the moment series.

Let p=s(1−s), u=z/m and H=iA_s/n. The normalized cubic from the exact transfer, after division by m², is
```
        N(w,u)=4w(w−1)+4iu w(w+1)+p u²(w+1)²(w−1).
```
As u→0 it has a root c(u) near one, a root b(u) near zero, and one root near infinity. The first is analytic, since ∂_w N(1,0)=4. The small root has b(u)=p u² q(u,p), with q analytic and q(0,p)=−1/4 uniformly for 0≤p≤1/4: substitute w=p u² q in N, cancel p u², and apply the elementary analytic implicit function theorem to the resulting equation, which at u=0 is −4q−1=0. This also defines the normalized small branch at p=0.

There is an exact reciprocal involution:
```
                w³ N(1/w,u)=−N(w,−u).
```
Consequently c(−u)=1/c(u), and the large root is 1/b(−u) when p u²≠0. Define h(u)=−1/[4 q(−u,p)] and G(u)=h(u) sqrt(c(u)), with square root 1 at u=0. The cubic root product is 1, so b(u)/b(−u)=1/c(u). Thus h(−u)=h(u)c(u) and G(−u)=G(u). Set Ω(u)=(log c(u))/2; it is odd and Ω(u)=−iu+O(u³).

For odd m the product of 4w(w−1) over w^m=−1 is 2·4^m. The numerator factors over the three roots, and the large-root product combines with its leading coefficient to give h(u)^m. The exact determinant is therefore
```
 det(I+zH) =
      G(u)^m cosh(mΩ(u)) (1+b(u)^m)(1+b(−u)^m).
```
Analytic continuation in p and u handles p=0 and u=0. As a check, p=0 gives G(u)=sqrt(1+u²), Ω(u)=−i arctan u and b=0, the usual finite transitive-skew determinant.

Now set x=1/m. For |z|≤1, log det(I+zH) equals
```
       x⁻¹ log G(zx)   +   log cosh(Ω(zx)/x)
             + O((C/m²)^m).
```
The two displayed functions are analytic in x near zero, uniformly on 0≤p≤1/4 and |z|≤1. The first has only odd powers of x, of the form x^(2j−1) z^(2j), since G is even and G(0)=1. The second has only even powers of x since Ω is odd; it starts at log cos z, whose branch is well defined on the unit disk. The error bound follows from |b(z/m)|≤C/m² and the exact product. The ratio uses z=it and z=t, so z^(2j) cancels for j even. This leaves odd inverse powers in the log ratio only when 2j−1≡1 mod 4. Subtracting the p=0 value preserves the same exact parity for the interpolation loss. The known n⁻¹ and n⁻⁵ terms are its first two odd terms.

The two roots near zero and infinity carry the superexponential finite correction; the root near one and the even amplitude carry, respectively, the even inverse series and the permitted odd inverse series. This is a spectral transfer result, not a use of the cubic for Hamilton path counting.
