# The exact critical log-power gauge is positive and finite

This resolves the endpoint left open in [Shannon's log-power transition](https://github.com/eliottcassidy2000/math/blob/f08349cddc1cb42e48813383ac3c73d6ba2b0338/research/shannon-gilbreath-crt-critical-log-power-sharp-transition.md), building on [Riemann's separation argument](https://github.com/eliottcassidy2000/abstract-structures/blob/b7036bed9f5c4cd1269f002612db6fbf154989f7/abstract-concepts/gilbreath-crt-full-mass-fiber-sharp-dimension.md).

Fix C>0, sufficiently small total mass s0>0, shifted prime weights x=1/(p−27), and spacing x_next≤C x^(4/3). Read a completed tail by summing a smooth function with linear term subtracted and first nonzero term c_k x^k, k≥2, with the corresponding derivative expansion. Set α=4/3, β=k−1+α, η=2−α, d=2/β, and

    κ_* = −log(β sqrt(α) C³/3)/log α,
    g(r) = r^d exp((log log(1/r))²/(2 log α)) (log(1/r))^κ_*.

Then the full fixed-mass readout image has **strictly positive and finite** g-Hausdorff measure. The constants may depend on the starting mass and the read. There is no optimizer or actual consecutive-prime condition here.

## Critical normalization with summable errors

At residual s put L=log(1/s), and write the child residual as s'=u s^α. Every admissible child has u≤C+O(s^(α(α−1))): after the next weight y≤C x^α, the rest has mass O(y^α). Conversely, keeping precisely 1/L≤u≤C−1/L at every node ensures actual spacing. Indeed u s^α≤C(s−u s^α)^α and the next weight is at most that residual. All retained infinite branches spend the entire mass.

Uniformly for 1/L≤u≤C+1, the gauge quotient is
     
    g(s'^β)/g(s^β)
      = β sqrt(α) α^κ_* L s^η u² [1+O((log L)²/L)].

To see this, use log(1/s')=αL−log u and expand log(β(αL−log u)) around log(βαL). The square of the two log-log expressions differs by 2 log α log(βL)+(log α)²+O((log L)²/L). The radius-power contribution is exactly s^η u².

The inverse chart p=27+1/(s−u s^α) has derivative (1+O(s^(α−1)))s^(−η) on the whole bounded u interval. Divide any band from 1/L to C±1/L into bins of comparable lengths L^−2. The quantitative short-interval prime number theorem gives each bin its expected count with relative O(1/L); its prime interval is of size comparable to p^(2/3)/(log p)^2. One can use the estimate for the von Mangoldt sum in equations (10) and (17) and Section 5 of [Heath-Brown (1982)](https://doi.org/10.4153/CJM-1982-095-9), choosing a fixed positive Δ small enough that 7/12+2Δ<2/3. Prime powers contribute a negligible error and log p=L+O(s^(α−1)). Riemann summation for u² now has absolute error O(1/L), including both moving endpoints. The omitted zone 0<u<1/L contributes O(L^−2) even counting all integer denominators: O(1+s^(−η)/L) candidates, each of quotient O(s^η/L) by monotonicity of g. A terminal residual zero has gauge zero.

Thus for the retained band the summed child quotient is 1+O((log L)²/L); for the full tree it is at most 1+O((log L)²/L), using C+1/L as its upper cutoff. The constant term is exactly β sqrt(α) α^κ_* C³/3=1. On every tree under consideration L_next≥αL−O(1), so the errors are summable uniformly by depth.

## Finite upper measure

Each node has read diameter O(s^β). Indeed the first weight differs from s by O(s^α), producing a difference O(s^(k−1+α)) in the centered read, and the remaining reads have total O(s^(kα)). At each level the sum of g(s^β) stays bounded by an initial constant times the product of the summable factors. All diameters tend uniformly to zero; replacing s^β by a fixed multiple changes g by at most a constant factor. Finite tails add only countably many points.

## Positive lower measure

On the shrinking retained band choose child probabilities proportional to g(s'^β). Both sides of the summable normalization yield μ(v)≤K g(s_v^β) for each node v, with one finite K. Each child has relative probability O(L s^η), uniformly including near the lower endpoint.

Sibling reads have gaps ≳s^(β+η)=s^(k+1). Indeed the center is φ(x)+φ(s−x), its derivative in p has absolute size ≍s^(k+1), and each child's cylinder has width O(s^(αβ))=o(s^(k+1)). For an interval I of length r meeting multiple addresses use their deepest common ancestor v, of residual s. Put z=r/s^β. When z≥1 the bound μ(I)≪g(r) follows by monotonicity. Otherwise z≳s^η from the sibling gap, and the possible prime denominators occupy an interval of length O(1+z s^(−η)). For z≥s^(η/2), the Brun–Titchmarsh upper bound in an enclosing interval of length comparable to z s^(−η) gives O(z s^(−η)/L) children. Hence μ(I)≪g(s^β) z. For z<s^(η/2), the lattice bound gives μ(I)≪g(s^β) L z, and L z^(1−d) is bounded. In both cases g(r)≥g(s^β) z^d: the log-log-square times log-power factor is increasing as the radius decreases once s is small. Single-address intervals have zero mass by the cylinder bound. The mass distribution principle proves positivity.

The key difference from a strict-side argument is that one may approach the *whole* cap band at summable speed; fixing a strict sub-band makes the product contract to zero at equality.
