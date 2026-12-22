# A smooth marked tail lowers the integer carry constant to 21

Improve the [upper constant of 180](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) in the unrestricted signed carry model:
`limsup L_min(r)/r^3 <= 21`.
The improvement comes from treating the tail constraint as an edge bound, not independently capping neighboring carries at b/8.5. A slow tail of magnitude 0.96b spends approximately 17 times its magnitude per edge, not 145 times.

## Polynomial representatives of the same jet

Use the prior integral ramp, b=17^r, D=17b+65, ratio a=64/81, and end of the ramp s<=12.1r-1 for all sufficiently large r. The tail must realize one fixed linear functional F(p) on polynomials of degree <r: the signed exterior geometric functional minus the occupied ramp (see [the exact moment identity](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md)). Its Hasse jet is integral.

Set M=21r^3 and h=ceil(sqrt(r)). For every integer shift 0<=u<h independently use the full grid I_u=[s+1+u,s+1+u+M] intersect Z. Let q_u be the unique representative of F under the positive definite grid inner product:
`F(p)=sum_{j in I_u} q_u(j) p(j)`.
The discrete and continuous squared norms on this interval have relative error O(r^2/M)=O(1/r). Indeed the quadrature error is bounded by total variation of p^2 plus a possible endpoint term. The endpoint term is at most r^2/M times the continuous squared norm by the shifted Legendre evaluation bound; variation is at most 2||p||_2||p'||_2. For the latter use ||p'||_2<=O(r^2/M)||p||_2: on the unit interval the normalized shifted Legendre degree-k derivative has squared norm 2(2k+1)k(k+1), and summing squared column norms up to k=r-1 gives O(r^4). The classical derivative integral follows by integrating by parts, using orthogonality against its second derivative and the endpoint derivatives. Rescaling gives the displayed bound. Thus the grid evaluation norm on the entire real interval is at most (1+o(1))r/sqrt(M).

Chebyshev now gives the exact exterior estimate cosh(2r sqrt(d/M)) at distance d, rather than bounding every ramp site by the furthest one. If p has grid norm one, this and the evaluation bound give
`|F(p)| <= (1+o(1)) b*r/sqrt(M) * [ sum_{j=0}^s cosh(2r sqrt((s+1+u-j)/M)) + O(1) ]`.
The O(1) comes from the exponentially decaying exterior functional as before: split the square root of s+1+u+n and absorb its n part into half the decay exponent. All bounds are uniform in u. Apply the evaluation bound again to q_u, whose norm is the norm of F, and pass the ramp sum to its Riemann integral. Consequently
`max |q_u|/b <= (1/21) integral_0^12.1 cosh(2 sqrt(x/21)) dx + o(1) < 0.96`.
For a direct constant check, set w=2sqrt(12.1/21); the integral divided by 21 is (w sinh(w)-cosh(w)+1)/2 < 0.954, by positive Taylor series with geometric remainder, or by bounding w<1.519. This includes slack for the o(1).

## Smooth the zero joins without changing one moment

Extend q_u by zero outside its grid and average the h solutions pointwise. The average realizes **the same F**, not a translated jet. Its height is at most 0.96b for all sufficiently large r. An interior difference of q_u is O(b/r) by Markov's polynomial derivative inequality on length M. At any fixed unit edge only two grids can have an endpoint jump; their contribution to the averaged difference is at most 1.92b/h. Thus every difference in the averaged zero-extended tail is o(b), including both joins.

An edge now satisfies
`|81y_j-64y_(j+1)| <= 17*0.96b + 64*o(b) < D`.
The initial ramp ends at zero and is untouched. Apply [simultaneous rounding of the quotient by (z-1)^r](https://github.com/eliottcassidy2000/math/blob/main/research/principia-critical-carry-integer-cubic-upper.md) to the averaged tail on the common support. The integral jet is unchanged and the edge perturbation is at most 145*2^(r-1)=o(b), absorbed by the strict margin. Both joins are included, and the extra length is O(r)+h=o(r^3). The pinned phase and the Collatz conjecture remain open.

## Three archive mechanisms used as analogies

- [The additive peel clock's sliding average](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/heraclitus_peel_clock_small_increment_germ_rigidity_20261212.md) regularizes jumps without enlarging the tested germ. Here average representatives with the same target functional, rather than shifting one representative and changing its target.
- [The two-interface Gold collar](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/gold_four_collar_20261019.md) checks the two joins separately from the interior. Here a pointwise smooth interior would not alone control either zero join.
- [The three-contact tournament source/shift decoder](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/chanpak_joint_placement_20261117/inverse/PROOF.md) retains the named suffix after a scalar rounding. The analogous discipline here is to round only the quotient, never the actual marked jet.

## Sharper endpoint-kernel bound: 14.71904 instead of 21

Use exactly the same shifted-grid representatives, but estimate the **kernel**, not the product of the two worst evaluation bounds. Put M=ceil(C r^3) for fixed C>0, and tau=ln(17)/ln(81/64). For a ramp site at distance d left of the grid interval and an evaluation x in the interval, the continuous reproducing kernel obeys
`|K(x,y)| <= (1/M) sum_{k=0}^{r-1} (2k+1) P_k(1+2d/M)`.
This uses |P_k|<=1 inside and parity plus positivity outside. The grid kernel differs from the continuous kernel by O(1/r) in the corresponding operator norm on the continuous polynomial space: write the grid Gram operator as A=I+O(1/r) by the squared-norm comparison, and use A^{-1}-I=O(1/r). The evaluation norms at interior and O(r)-exterior sites are O(r/sqrt(M)), uniformly, so the kernel perturbation is O(1/r^2) per ramp site. With O(r) ramp sites this is o(1) in the bound on q_u/b. The infinite geometric contribution remains O(1/r) using the earlier extrapolation estimate.

For d/r=x in a bounded range and k/r=t, the shifted Legendre expansion
`P_k(1+2d/M)=sum_{j=0}^k binom(k,j) binom(k+j,j) (d/M)^j`
converges uniformly to `sum_{j>=0}(t^2 x/C)^j/(j!)^2`. For each fixed j the rescaled coefficients converge uniformly, and the tails are dominated uniformly by a constant-to-the-j divided by (j!)^2. Summing along the occupied ramp (at most tau*r+o(r) sites with carry <=b), and over degrees, gives the limiting upper bound
`max |q_u|/b <= (1/C) integral_0^tau integral_0^1 2t sum_{j>=0}(t^2 x/C)^j/(j!)^2 dt dx + o(1)`
`= sum_{j>=1}(tau/C)^j/(j!)^2 + o(1).`
In particular C=15 gives less than 0.985 even if tau is replaced by 12.1, verified by summing six terms and bounding the tail geometrically. The shift average again makes the change per edge o(b), and the quotient rounding still fits. Let q* solve sum_{j>=1} q*^j/(j!)^2=1. The result is
`limsup L_min(r)/r^3 <= tau/q* = 14.7190331134... .`
This is an upper bound in the unrestricted signed model, not a claim of sharpness.