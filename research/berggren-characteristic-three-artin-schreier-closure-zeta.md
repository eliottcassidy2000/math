# The characteristic-three Berggren closure has an exact zeta factorization

[Euler's characteristic-five census](https://github.com/eliottcassidy2000/math/blob/46578c96035afe2d95f2f05865504166f2f0fb97/research/berggren-tetrahedral-closure-frobenius-exact-fiber-census.md) uses the genus-zero Kummer closure. At three the actual four-port cross ratio instead gives a genus-two Artin–Schreier intermediate and an *unramified* Klein-four cover of it. Both have explicit equations, and counting just over F₃ suffices to recover the genus-five numerator:
```
L_D(T) = (1+2T+3T²)^2,
L_closure(T) = (1+2T+3T²)^2 (1+3T²)^3.
```
Here the closures and zeta functions are of smooth projective models over F₃.

## The marked resolvent and both sign registers

For the [four-port quartic](https://github.com/eliottcassidy2000/math/blob/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e/research/berggren-cross-ratio-tetrahedral-specialization-at-five.md), in characteristic three put t=y−1. It becomes (y^4+(λ+1)y−λ). The three squared pair sums of its roots are the roots of the cubic (z³+λz−(λ+1)^2); this follows from the elementary symmetric expressions for the resolvent of a quartic with zero cubic and quadratic terms. Their square roots recover the quartic roots by adding the marked pair sums and dividing by two.

Use the discriminant coordinate (u²=−λ), and set (z=1+uv). The resolvent then gives the exact equations
```
D:             v³−v = u−u⁻¹,
three roots:   z_i = 1+u(v+i),     i∈F₃,
product:       ∏ z_i = (1−u²)².
```
The oriented quotient thus contains an Artin–Schreier three-cycle; its sign lift is obtained by adjoining square roots of any two named z_i. The product relation fixes the third. These are genuinely independent, because the full geometric monodromy is S₄ and the resolvent quotient is S₃. The equations explicitly construct the F₃ Galois closure. Both intermediate and full closure are geometrically connected.

The poles of u−u⁻¹ at zero and infinity are simple. On D their two unique places have u-valuations 3 and −3, respectively, and v-valuation −1. At zero each z_i is a unit; at infinity each has pole order four. At a finite zero of z_i, the equation
```
z_i³−u² z_i=(1−u²)²
```
forces u=±1 and gives vanishing order two, since the coefficient of z_i there is a unit and u−u₀ is a local parameter. Every divisor valuation of z_i is even. Each quadratic sign cover D_i→D is therefore unramified, hence genus three, and the full degree-four cover over genus-two D is unramified of genus five. This is an explicit alternative to [the wild inertia calculation](https://github.com/eliottcassidy2000/math/blob/561e06b8a503499c286ee389e21359767f56532b/research/berggren-cross-ratio-characteristic-three-wild-conductor-genus.md) on the lower λ line.

## Exact numerator from marked quotients

Put (w=u+u^{-1}); then (w²=(v³−v)^2+1=v^6+v^4+v²+1). The two complementary involutions changing the sign of v, with or without changing the sign of w, give elliptic quotients
```
E_+:  W²=X³+X²+X+1,
E_-:  W²=X(X³+X²+X+1).
```
Their invariant subspaces split the first cohomology of D: both have dimension two and are the two complementary eigenspaces for the sign change of v, since the hyperelliptic involution acts as minus one. Each elliptic quotient has six rational points over F₃ (one point at infinity on the cubic, two on the monic quartic). Their traces are −2, proving L_D.

The three D_i are isomorphic over F₃ by v↦v+1. To count D_0, at the two ramified u-places on D (zero and infinity), the normalized unit of (z_0) has residue 1 (divide by v⁴ at infinity); hence each splits into two rational places. Above u=1 and u=−1 there are three v-values. Exactly one gives z_0=1, one gives 2, and one gives zero. At a zero the square-removed leading unit is (-4=-1), from (z_0/(u-u_0)^2) in the displayed cubic, so that point does not split. Thus D_0 has 8 rational points, as does D. Its dimension-two nontrivial quadratic cohomology has trace zero and alternating nondegenerate pairing, hence determinant 3 and numerator (1+3T²). The three nontrivial sign eigenspaces of the full Klein cover are exactly these quadratic contributions. Multiplying yields the claimed L-polynomial.

In particular the genus-five closure has Jacobian factors of dimensions **2+1+1+1** up to the rational eigenspace decomposition. At five the earlier [Kummer conic](https://github.com/eliottcassidy2000/math/blob/5f95a1ce88fc1bad2e25780ca81dc319d0d8544e/research/berggren-tetrahedral-five-explicit-kummer-closure.md) instead has no positive-genus factors. This is a literal arithmetic-geometric 3→5 comparison, not a claim about Fermat primality.

Three archived moves: [the marked K4 carry](https://github.com/eliottcassidy2000/math/blob/3718b83d9114c09f3a01470a2b43d40e66ecaca4/research/rule90-k4-sierpinski-overlap-gram-sharp-energy.md) separates each input from its sign parity; [the named Berggren collision partitions](https://github.com/eliottcassidy2000/math/blob/e256288fef3731022be6c73b8bc0901087aa7f02/research/berggren-prime-power-exact-named-collision-partitions.md) keep the three pairings explicit; [the homogeneous Tate mark](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) keeps the local valuation rather than quotienting it away. Here the even valuations are exactly what make the higher sign cover unramified.
