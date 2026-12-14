# Actual square-sum conflicts have a tangent-independent radial density

Fix odd C>0, and let x,y be the ordered positive port roots in an actual conflict x²+y²−z²=2C, z≥0. Let κ_C be the positive mean of the number of roots of 2u²=C modulo k, as k varies. For any bounded Jordan-measurable region W in the positive quadrant,
```
#((x/M,y/M)∈W) = (κ_C/2) M ∫_W dx dy / √(x²+y²) + o(M).
```
The same limit holds after discarding the diagonal and any finitely many inadmissible small port roots. In particular the total ordered physical conflict count through M is **(κ_C log(1+√2)+o(1))M**. This is an edge count, not a positive-density matching or an independence bound.

## From the common layer congruence to macroscopic transport

Use a fixed primitive Pythagorean direction (a,b,h), with positive legs, and angle θ₀ determined by (cos θ₀,sin θ₀)=(a/h,b/h). As in the [all-tangent layer chart](https://github.com/eliottcassidy2000/math/blob/cb7d7113a75fafe2ff9a79bd165daf46f4bc5864/research/square_sum_every_primitive_pythagorean_tangent_20261214.md), put S=ax+by, V=bx−ay, k=hz−S. Pick an odd B≡b/a mod h². At every k≥1 the parameter u satisfies 2u²≡C mod k, with V=2hu−kB and S=(V²−k²−2Ch²)/(2k). Only finitely many physical conflicts have k≤0: k=0 is incompatible with nonsquare 2C, and k<0 requires bounded S.

The quadratic polynomial 2u²−C is primitive (C odd) and irreducible. Its root counts have mean κ_C>0, by the [quadratic root-count mean](https://www.ford126.web.illinois.edu/wwwpapers/HFxyz.pdf#page=5). [Hooley’s all-moduli equidistribution theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-distribution-of-the-roots-of-polynomial-congruences/03AADC7A245CD6CEC720223D5D8162A3) makes the normalized roots u/k mod 1 uniformly distributed as k ranges up to any cutoff. Taking differences of two cutoffs gives product measure in k/M and fractional phase. On a band k/M≥δ>0, a bounded physical box permits only finitely many integer translates of fractional u/k, uniformly in M. Thus the marked parameter measure, after division by M, tends to κ_C dk du/k in the scaled variables k,u, or κ_C dk dV/(2hk) since u=(V+kB)/(2h). Boundaries can be tested by ordinary rectangles and approximation. For fixed δ the term 2Ch²/M² in the scaled inverse tends uniformly to zero.

In limiting physical coordinates write R=√(x²+y²); then k=hR−ax−by and V=bx−ay. The Jacobian of (k,V) with respect to (x,y) has determinant h k/R. It exactly cancels the tangent and lag factors in the parameter measure, leaving κ_C dx dy/(2R). In polar coordinates this is simply κ_C dr dθ/2. The square integral is 2 asinh(1). Sets of area zero away from the origin, including the diagonal, do not change the leading term.

## Uniform thin band and angular crossover

For a fixed tangent and any 1≤k≤M, completing the square in the coordinate quadratics shows that the valid U=2u interval differs from |U|≤√(2kM/max(a,b)) by sets of total length O_{a,b,h,C}(k). Explicitly each upper-limit endpoint shifts by O(k), and positivity, equality of the two roots, or tiny root labels can only exclude O(k) around the origin or isolated points. Indeed the leading coordinate coefficients are a/(2k), b/(2k), and all lower coefficients contribute O(|U|+k) at fixed direction. Counting in each class of period 2k yields
```
N_k(M) = ρ_C(k) √(2M/(k max(a,b))) + O(ρ_C(k)),
```
uniformly in that range. Hence the k≤δM edges contribute O(√δ M), allowing δ to tend to zero in the macroscopic result. Independently, summing the uniform estimate and using the root mean gives, for 1≪Y=o(M),
```
#(1≤k≤Y) ~ 2 κ_C √(2MY/max(a,b)).
```
Thus the [3:4 thin-band law](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md) holds on every fixed primitive Pythagorean ray. At C=23 one has κ_C=2L(1,χ_184)/(3ζ(2)).

For a fixed macroscopic cutoff k≤λM inside the unit square the coefficient is
```
(κ_C/2) ∫₀^(π/2) min{1/max(cos θ,sin θ), λ/[h(1−cos(θ−θ₀))]} dθ.
```
The interval squeezed around θ₀ produces the √λ thin-band slope; the radial density away from the tangent is nevertheless the same for every choice of Pythagorean frame. This separates the growth of each marked geometric slice from how the graph concentrates its edges on shared endpoints.
