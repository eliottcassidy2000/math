# Exact discrepancy profile for radix-four earliest-hit sums

[Lagrange’s discrepancy theorem](https://github.com/eliottcassidy2000/math/blob/d4fa562fb4e8f256fa5b603d598f3baf0711efd7/research/gilbreath-radix-four-hit-convolutions-singular-but-equidistribute.md) proves order rho^k for the distribution nu_k of k normalized Gray earliest-hit addresses summed modulo one. The exact normalized interval profile is a single lacunary primitive, independent of k after a rotation and a sign.

Write mu for the law of X=sum_{j≥1} B_j/4^j, with fair independent bits. Write `rho=prod_{j≥1} cos(pi/4^j)`, and let `eta_k` be the law of the sum translated on the circle by k/3. Put
```
F(x) = (1/pi) sum_{s≥0} 4^(-s) sin(2 pi 4^s x).
```
For every directed circle arc I=(a,b), uniformly in its endpoints,
```
(-1)^k rho^(-k) * [eta_k(I)-|I|]
    = F(b)-F(a) + O(k kappa^k),
kappa=cos(3 pi/16)/cos(pi/16)<1.
```
In particular the full arc discrepancy divided by rho^k converges to exactly `max F−min F` (numerically about 0.7693). There is **no parity or mod-six split in the constant**. An arc profile without rotation does depend on k, but the maximum over arcs cannot see that rotation or sign.

## Proof

Use negative exponent Fourier coefficients. The positive Fourier coefficient of mu at 1 is rho times exp(−pi i/3), by centering each bit. It is exactly the same at every 4^s by invariance under multiplication by 4. Translation by k/3 multiplies the kth convolution’s coefficient at 4^s by exp(−2 pi i k 4^s/3)=exp(−2 pi i k/3), because 4^s=1 mod 3. Hence all positive and negative extremal modes of eta_k have coefficient exactly `(-1)^k rho^k`. Every other nonzero coefficient has modulus at most `(kappa rho)^k` by the uniform Fourier gap from Lagrange’s proof.

For an arc I, use the periodic [Beurling–Selberg trigonometric majorant and minorant](https://arxiv.org/abs/0809.4050) of degree L, each with integral differing from |I| by O(1/L). Each differs from the arc indicator in L¹ by O(1/L), by the sign of the approximation error. Consequently its coefficient at any frequency differs from the arc coefficient by O(1/L). When integrated against eta_k, the non-extremal frequencies give O((kappa rho)^k log(2L)), since the arc coefficient is O(1/|n|) and the sum of degree-L coefficient errors is O(1). Replacing the coefficients at ±4^s up to L by the exact arc coefficients costs O(rho^k log(2L)/L). The tail of the extremal arc coefficients costs O(rho^k/L) because 4^s is geometric. Choosing L=ceil((kappa rho)^(-k)) proves the normalized error above. Integrating the cosine modes yields F(b)−F(a). Endpoints cause no differences because each mu convolution is nonatomic.

## Exact aperture constants

If D_k(ell) is the interval discrepancy with arc length exactly ell, then
```
rho^(-k) D_k(ell) → sup_x |F(x+ell)-F(x)|.
```
For ell=1/2 this is **2/pi**; for 1/4 it is **sqrt(2)/pi**. Indeed every mode after 1 cancels, leaving the elementary first harmonic. The corresponding constant at ell=1/3 and 2/3 is **4sqrt(3)/(3pi)**. At 1/3 every sine difference is sqrt(3) times cos(2 pi 4^s x+pi/3); the geometric upper bound is attained with every cosine −1 at x=1/3. Complementation treats 2/3. More generally at ell=a/4^r only the first r frequencies can survive, so the exact length-specific leading constant is the maximum of a finite trigonometric polynomial.

The global numerical value can be reproduced with nine modes and 131,072 equally spaced inputs. For the unscaled sine series the omitted tail is at most (4/3)4^(-9) and the ninth partial sum has Lipschitz bound 18 pi. An exact expression for the global constant is the oscillation of F; the numerical estimate is not needed for the proof.

This concerns the limiting address model, distinct from the finite [odd-wheel mixing theorem](https://github.com/eliottcassidy2000/math/blob/663ad5e9adc08c73ebd3d3385830f426542eaf3c/research/weil-gilbreath-gray-first-hit-odd-wheel-mixing.md) and from any prime-window estimate.
