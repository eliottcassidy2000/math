# When a mass lattice prevents the third-order Artin retuning

The [third-order scalar mesh](https://github.com/eliottcassidy2000/math/blob/291de58eb17edf32ca4f9fb856eb9e65034909a7/research/artin-adaptive-bin-envelope-second-third-order-wall.md) has a continuous variance rebate. Here imposing a finite mass lattice yields a *sharp dead zone*: with R² equally spaced mass addresses on [0,J] (R² intervals, R²+1 endpoints), equal-mass bins achieve the optimal third coefficient if and only if
```
J [max b − min b] ≤ 1.
```
Above this threshold a positive third-order saving is possible. This is a scalar discretization result, not a change to the original uniform spatial Artin bins.

## Mass lattice proof

Use y=∫√f, J total mass, M=J/R and b=(log H')' in mass coordinate for its inverse H. Assume positive nonincreasing C³ f on a compact interval. The allowed masses are m_i=M+(M²/J)j_i for integers j_i with Σj_i=0. For an optimal competitor m_i=O(M) without needing an exchange argument: monotonicity gives cost≥Σ m_i², while the cost of the equal-mass competitor is J²/R+O(M²). Consequently Σ(m_i−M)²=O(M²) and max m_i=O(M). The next-order estimate in the [continuous expansion](https://github.com/eliottcassidy2000/math/blob/e3967be5191bce75bd96810a1b0c1b68b6415312/research/artin-adaptive-left-bins-sharp-third-order-variance-rebate.md), with the very same equal-mass comparator, gives Σ(m_i−M)²=O(M³). Its uniform third-order subtraction now gives
```
cost − equal-mass cost
  = M⁴ Σ [j_i²/J²+2b(iM)j_i/J] + O(M⁴).
```
This step applies to all optimizing snapped grids, not just bounded one-tick changes. It also applies directly to a candidate with bounded j_i.

Let b_mid=(max b+min b)/2. Since Σj_i=0, replace b(iM) by b(iM)−b_mid without change. The quadratic sum is at least [1−J osc(b)] Σ|j_i|/J², because j²≥|j| for integers. If J osc(b)≤1 there is no order-M³ improvement, and the equal grid attains the third coefficient. Conversely if J osc(b)>1, there are disjoint fixed positive-length neighborhoods of a high and a low value where every high/low pair differs by >1/J plus some uniform positive margin. For a positive fraction of the R paired indices set j=−1 at each high site and j=+1 at each low site, with the rest zero. Each pair strictly saves a fixed multiple of M⁴, making the total saving at least a positive constant times M³. This proves sharpness at equality as well.

More generally use R·L equal mass ticks and L/R→κ>0. The threshold is κ J osc(b)≤1 in the limiting third coefficient. Indeed replace 1/J in the preceding computation by R/(LJ). Below or at the limiting threshold the negative lower bound, if any, is o(R) in the bracket since Σ|j_i|=O(R) for a snapped optimizer; above it the same bounded one-tick construction applies. A uniform R² tick budget is therefore not an automatic substitute for the continuum answer. It can erase the full variance rebate even when b is nonconstant.

Three prior proof moves transfer here: [Fermat rail cut certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-wider-rail-exact-helly-row-certificate.md) suggest keeping a literal paired move rather than just a relaxed discrepancy; [Erdős #600 shell mesh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-jump-witness-collisions-monotone-shell-mesh.md) supplies the mass-before-endpoints viewpoint; the [cyclotomic trace/quadrature split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-trace-vs-two-quadrature-wheel-read.md) distinguishes a continuous optimization from the result permitted by a finite register.
