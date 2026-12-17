# Exact finite collapse threshold for the symmetric elliptic mesh

The [symmetric scalar comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ccf778e441500ad2be5b954e2dc07842e2d39395/research/artin-reflection-symmetric-mesh-fifth-order-and-schwarzian-rigidity.md) reduces constant positive Schwarzian, in its notation K=−α²/3, to cell price sin²(αz)/α² in mass width z. Assume 0<T=αJ<π so the full interval has a regular real projective chart. The exact finite infimum for R≥2 is
```
  α^(−2) min{ sin²T, R sin²(T/R) }.
```
There is a unique crossing T_R in (0,π) satisfying sin T_R=√R sin(T_R/R). For T<T_R the equal mesh is uniquely optimal. For T>T_R only single-cell collapse minimizes on the closed simplex, so with strictly positive widths there is an infimum but no minimum. At equality the closed minimizers are the equal mesh and collapsed meshes, except R=2, T=π/2 when all splits tie.

## Two-cell exchange

For two angular widths a,b with sum t, cosines give
```
  sin²a+sin²b = 1−cos t cos(a−b).
```
Thus if t<π/2 equality is forced; if t>π/2 a minimum in the closed pair simplex is attained only by merging; if t=π/2 any repartition ties. A global minimizer on the closed simplex with smallest support therefore has its positive widths all equal. This yields min over 1≤k≤R of F(k)=k sin²(T/k). For k≥3 its derivative has the sign of tan(T/k)−2T/k, which is negative for T/k≤π/3 (tan x/x is increasing there and its endpoint is 3√3/π<2). For T≤π/2, F(k) strictly decreases for k≥2; moreover F(1)≥F(2), strictly below the π/2 equality in T. For T>π/2, F(2)>F(1) because F(1)/F(2)=2cos²(T/2)<1. Therefore only 1 and R are needed. The ratio sin T / sin(T/R) strictly decreases, since u cot u decreases on (0,π), proving the crossing. Any other unequal global minimum could be repeatedly merged on π/2 ties to reduce its support. If it cannot merge below two, its last equal-support minimizer is neither R nor 1. If it can merge to one, the last two widths must sum to π/2, forcing T=π/2. This gives the stated equality exceptions. In the T≤π/2 comparison the preceding strict inequality is F(1)>F(2) for T<π/2.

At R=2, T_R=π/2. At R=3, T_3=3 arcsin sqrt((3−√3)/4). The thresholds increase to π. Expanding sin(π−T_R)=√R sin(T_R/R) gives π−T_R=π/√R−π/R+O(R^(−3/2)).

## Cap extension

If angular widths are constrained by 0≤a_i≤C, feasible when RC≥T, there is an exact finite formula: minimize
```
  α^(−2)[ k sin² C + l sin²((T−kC)/l) ]
```
over k=0,…,R, l=1,…,R−k with 0≤T−kC≤lC, plus l=0 when T=kC. In fact for each k only the smallest and largest admissible l are necessary. Choose a minimizing sorted pattern with the fewest free widths (strictly between zero and C). Two unequal free widths either improve under equalization (t<π/2), improve when moved to the cap/zero boundary (t>π/2), or tie on that boundary (t=π/2), reducing the number of free widths. Thus all free widths agree. For fixed remaining total S<π, l sin²(S/l) increases then decreases, with at most one interior maximum: for S/l ≥π/2 its derivative is positive, and below π/2 the sign is that of tan(S/l)−2S/l. The endpoint minimum follows.

Archive leads: [the mass-lattice dead zone](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md) distinguishes a sharp finite regime from asymptotic gain; [the integral projective seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-frobenius-marks-and-integral-projective-seams.md) motivates recording pair relations rather than individual endpoint prices; [cross-incidence walk algebra](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/projective-seam-cross-incidence-walk-algebra.md) likewise distinguishes a full composable pair from projected statistics. The result is entirely about the symmetric scalar model, not the Lean common-grid arithmetic.
