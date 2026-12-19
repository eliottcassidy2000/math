# The nonlinear Rule 126 contact envelope has the same adaptive plateau, up to an exponentially small relative gap

The [adaptive linearized plateau](https://github.com/eliottcassidy2000/abstract-structures/blob/1f1c6325838646873c326d37156d1e05eb2aa2ac/abstract-concepts/rule126-adaptive-depth-reads-global-plateau.md) uses two opposite quadratics. The quadratics can be lifted to two *actual fractional-linear laws*, retaining a fixed indistinguishable transcript over every permitted depth. This yields a quantitative nonlinear comparison, not exact equality of nonlinear minimizers.

Use laws y(k)=w+d/(k+b) in a compact box of parameters with nonempty interior, d bounded below by a positive constant, and k+b≥η>0 at all permitted integer depths 1≤k≤N. Allow e≥1 outliers on distinct physical sites, with e fixed, and error ≤εr^(−k) elsewhere. Put τ=εr^(−N), let b_max be the upper pole parameter in the box, and write T_e={2e,2e+1,2e+6} in offsets below N. Let

    U_N= τ N² G_N(T_e;b_max),

with G_N as in the [finite-depth local plateau](https://github.com/eliottcassidy2000/math/blob/4481953f26b38ae40023c133c9e7c90764900837/research/weil-rule126-spare-read-plateau-uniform-finite-depth.md). With at least 2e+4 allowed reads, the nonlinear minimax radius, including randomized adaptive readers measured in worst-case expected absolute error, lies between

    U_N (1−O(τ N³)) and U_N.

The constants depend on the fixed box, e and r; take N large with ε fixed or bounded. The lower bound allows the reader to inspect every depth.

## Upper bound from one seed

Use one fixed optimal seed. The difference of two laws has a quadratic numerator and denominator (k+b_1)(k+b_2), positive and no greater than (k+b_max)². On all shared good sites the absolute numerator is therefore at most twice the band weighted with b_max. The exact finite-depth local seed certificate bounds the difference between limits by 2U_N. Return the midpoint of the feasible range of w.

## Exact lift for the lower bound

Choose interior w_0,d_0 once. Set b_0=b_max−KτN⁴, with K a sufficiently large fixed constant. Use the quadratic P with highest leading coefficient under all bands

    |P(k)| ≤ τ r^(N−k)(k+b_0)²,     k≤N−2e.

It is the extremizer at the three offsets T_e. Indeed these are the unique cheapest triple at b_0 for all large N (strict bounded-offset gaps and the remote exclusion); adjoining any number of older reads cannot change the optimal triple. Quadratic strip duality then puts the same extremal quadratic inside every band. Its leading coefficient is τN²G_N(T_e;b_0).

In the variable z=k+b_0 write 2λP(k)=Az²+Bz+C, with λ=1−K'τ²N⁸ and K' a sufficiently large constant. The interpolation nodes have bounded mutual spacings and are N+O(1), hence A=O(τN²), B=O(τN³), C=O(τN⁴). Define two laws with parameters

    w_±=w_0±A/2,      d_±=d_0±B/2,      b_±=b_0±δ,

where δ is the small real root of Aδ²+2d_0δ+C=0. That root exists for large N and is O(τN⁴), by the quadratic formula or monotonicity in a small interval. Choosing K sufficiently large keeps both poles in the box, and the other parameters remain interior. Their exact difference is

    y_+(k)−y_−(k) = 2λP(k)/(z²−δ²).

All older sites obey |y_+−y_−|≤2τ r^(N−k), because λ≤1−δ²/z² uniformly; here z≥η and K' absorbs the square of the shift bound. Now prescribe the midpoint reading at every older site, and split the deepest 2e sites into groups of e where the transcript reports one exact law or the other. The same full transcript fits both laws with at most e outliers apiece. No adaptive or randomized selection can tell which law generated it. The average absolute error against the two possibilities is at least half their target separation, namely λτN²G_N(T_e;b_0).

On the fixed three active offsets the denominators' square factors differ relatively by O(τN³) when b_0 is substituted for b_max. The extra factor 1−λ=O(τ²N⁸) is smaller for large N. This proves the asserted gap. The proof concerns the nonlinear adversarial envelope only, not the actual Rule 126 trace or a Rule 30 prize.
