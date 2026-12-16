# A linear-in-degree upper width in the short-gap-one divisibility class

The [localized sinc bound](https://github.com/eliottcassidy2000/math/blob/3b6aaebdc0aabae8da61bafa994152a0cdd29227/research/gilbreath-short-gap-one-sinc-kernel-linear-degree-width-fence.md) gives a width cost of order \(d z\), beyond the independent valuation obstruction. This order also suffices **on the large-multiple tail for each fixed degree**: let \(r=d-4\ge2\). For each such fixed \(r\), every sufficiently large even \(z\) satisfying the [exact valuation condition](https://github.com/eliottcassidy2000/math/blob/4687163195c4607e074436e43c1648632ce1c9f2/research/gilbreath-short-gap-one-all-degree-exact-dyadic-valuation.md) has a distinct-flip realization on the first dyadic pair-slot count \(b\ge8(r+1)z\). Thus \(b<16(r+1)z\). Both holes' pairs are complete, there are no lone partners, and the hole center may be taken within one pair-slot unit of the board midpoint. The threshold on z can depend very strongly on r: this does not optimize the smallest valuation-allowed z as r grows.

## A bounded reproducing density at linear aperture

Use the [positive box identity](https://github.com/eliottcassidy2000/math/blob/c34cfb8ef92a9d060856381df8da5824faaf2b07/research/gilbreath-octic-positive-box-geometry.md). Its target measure has total mass \(8z\), supported on points within \(z/4+O(1)\) of its center in pair-slot units (five offset meshes, no signed lone correction). In normalized coordinates \(t=(2j-(b-1))/b\), put its atoms at s. Centering by choosing the even translation gives \(|s|\le (z/2+O(1))/b\), hence \(|s|\le 2z/(3b)\) for large z. We want a signed density with these moments, after dividing the target by b.

Let \(U_j\) be the Chebyshev polynomials of the second kind, \(U_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta\). They are orthonormal for \(w(t)\,dt=(2/\pi)\sqrt{1-t^2}\,dt\), directly by sine orthogonality. For the uniform probability measure \(dt/2\) on \([-1,1]\), the reproducing density of evaluation at \(s\) on polynomials of degree ≤r is
\[
g_s(t)=2w(t)\sum_{j=0}^r U_j(s)U_j(t).
\]
This is a signed density, not a nonnegative test polynomial. Weight it by the masses of the normalized box and sum to obtain a density \(g\) with the desired moments.

Write \(n=r+1\), so \(|s|\le1/(12n)\) and \(|\arcsin s|\le1/(6n)\). In the numerator of \(U_{k-1}(s)\), bound the odd k terms by one. For even k use \(|\sin(k\arccos s)|\le k|\arcsin s|\). Also \(\sqrt{1-t^2}|U_j(t)|\le1\), including at the endpoints by continuity. Therefore
\[
|g(t)|\le \frac{8z}{b}\frac4\pi
 \frac{\lceil n/2\rceil+n(n+2)/(24n)}{\sqrt{1-1/(144n^2)}}
 <0.95 .
\]
For the last inequality use \(8z/b\le1/n,\ \lceil n/2\rceil\le2n/3,\ (n+2)/24\le5n/72\) for n≥3. The crucial point is the semicircle factor: it cancels the endpoint growth of \(U_j(t)\). This gives order r, not order \(r^2\), simultaneously across the whole board.

## From a real density to distinct physical slots

For fixed r, sample g at the b site midpoints, omitting the two missing pair slots. For each monomial \(t^j\), \(0\le j\le r\), the average signed sample differs from its target integral by \(o_r(1)\) as b→∞. This is uniform in the construction: for fixed r the family consists of \(\sqrt{1-t^2}\) times polynomials with coefficients in a bounded set, since the box mass divided by b and the s range are bounded. To correct the residual vector \(e\), put \(\phi(t)=(1,t,\ldots,t^r)^{\mathsf T}\) and use the average Gram matrix \(G_b=b^{-1}\sum_{j\ {\rm available}}\phi(t_j)\phi(t_j)^{\mathsf T}\). It tends to the invertible uniform moment Gram matrix. Adding \(\phi(t_j)^{\mathsf T}G_b^{-1}e\) to each sampled coefficient is an exact refit of size \(o_r(1)\), so all signed weights still have magnitude ≤0.97 eventually.

Converting these signed weights to fractional flips puts the target in a fixed contraction of the distinct-slot zonotope. The valuation condition makes the binomial target integral on the sufficiently large dyadic board (and the even translation preserves that lattice). The [interior saturation theorem](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md) now supplies an exact subset of available slots, since its required \(O_r(\log b/b)\) margin eventually lies below the fixed slack. This step is why the width upper bound is a tail result, not a uniform numerical onset in d.

For reference, in the small-angle estimate the limiting density bound at \(b\ge K n z\) is at most \(16/(\pi K)+4/(\pi K^2)\) as n grows and z is sufficiently large for each n (use \(|s|\le (1+o(1))z/(2b)\)). Thus constants such as \(K=6\) also work for large enough r on its large-multiple tail, before rounding the width up to a power of two. The qualitative linear-degree upper scale does not claim the optimal constant, and none of these virtual sign constructions supplies an actual prime-gap tape.
