# The cheapest hidden scalar with variable reading depth is linear, not cubic

Combine the [optimal factorial staircase](shannon-many-height-invisible-center-optimal-factorial-staircase.md), [variable depth determinant theorem](euler-multiheight-affine-variable-reading-depth.md), and [minimal invariant translation bank](lagrange-multiheight-affine-minimum-translation-bank.md). Fix odd p, number r≥1 of translation copies, desired center order p^H and allowed image order ≤p^D. We allow the depth u≥1 and the whole finite abelian group E to vary; the affine piece is Q=V^r⋊Aut(E) with V invariant of exponent p^u. Its top height is a=H+u. The question is minimum **actual order**, not a nominal rate.

## 1. Fixed depth: the exact optimal bank and gaps

The smallest V with this exponent is p^H E, and every admissible V contains it by the invariant-subgroup theorem. The determinant and center data are unchanged, so the optimum uses this smallest V. The depth-u determinant condition at cumulative rank x is
```
g_x ≤ c_u(x)=u+D+v_p(x).
C_u(m)=(u+D)m+v_p(m!).
```
For fixed a and u, the same proof as the factorial staircase applies: fill all labels x=1,…,m−1 to capacity, and the last label m partially, where m=min{m:C_u(m)≥a}. All multiplicities are one. The endomorphism charge is Σ x² g_x. The translation exponent for the minimal bank is Σ_i m_i max(0,a_i−H), equivalently the sum of the cut labels of the *highest u layers* (the first u labels in the sorted list of a layers). For the optimal shape that sum is exactly u, since the first gap is at least u (or a≥u if m=1). Any competing list has no smaller endomorphism or translation cost, and its invertibility fraction cannot compensate the increase in rank, as in the original proof. Thus the optimum is unique for fixed u, and
```
|Q_min(u)|=(1−1/p)^m p^E,
E=r u + Σ_(x<m)x²(u+D+v_p(x))
       +m²[H+u−C_u(m−1)].
```
In particular this combines the *smallest invariant bank* with the cheapest Ferrers shape; allowing a larger subgroup cannot reduce the group order.

## 2. Exact finite optimizer across all depths

If H≤D, take m=1,u=1; every depth has m=1 and the cost is increasing. Now H>D. The condition that m≥2 is the first feasible rank is precisely
```
(m−1)u ≥ H−Dm−v_p(m!),
(m−2)u < H−D(m−1)−v_p((m−1)!).
```
The second inequality is automatic when m=2. For all u≥max(1,H−2D), the rank is two and the exponent increases at rate r+1. Hence one need only examine u≤max(1,H−2D). For each possible m, the two inequalities describe an integer interval of depths; the exponent E is affine there, with slope
```
r + (m−1)m(2m−1)/6 − m²(m−2).
```
The correction factor (1−1/p)^m is constant on that interval. Compare only one endpoint (both if the slope is zero), then compare the resulting finite list of actual orders. This is an exact solution including integrality and factorial carry effects, without a search over Ferrers diagrams. A rank that has no admissible integer u is skipped.

## 3. Linear asymptotic and discrete phase thresholds

Keep p,D,r fixed and let H grow. Put S_m=m(m+1)(2m+1)/6. Then the exact optimum just derived satisfies
```
log_p min |Q| = H · min_(m≥2) (S_m+r)/(m−1) + O_(p,D,r)(1).
```
Proof: the m=2 construction costs (5+r)H+O(1), so any optimizing rank is bounded independently of H. Indeed for m≥8, a>C_u(m−1)≥(u+D)(m−1), whereas C_u(floor(m/2))≤(u+D+1/(p−1))m/2≤3(u+D)m/4. At least an absolute positive fraction of the a units are therefore assigned to labels ≥m/2. Their squared charge is ≫H m². The invertibility factor costs only O_p(m), so unbounded m is not optimal.

For bounded m, the depth interval has endpoints H/(m−1)+O(1) and H/(m−2)+O(1) (upper endpoint omitted for m=2). At the first endpoint, every gap equals u+O(1), giving the coefficient (S_m+r)/(m−1). At the other endpoint the last gap is O(1), giving the preceding rank's coefficient (S_(m−1)+r)/(m−2). Affineness implies one endpoint wins. Conversely every m≥2 is approached by a feasible canonical construction with u=H/(m−1)+O(1): choose u by rounding up the first interval inequality, and for sufficiently large H the second holds. This proves the asymptotic with bounded error.

The minimizing linear coefficient changes from rank m to m+1 exactly at
```
r_m=(m−1)(m+1)²−S_m = (m+1)(4m²−m−6)/6.
```
These thresholds are strictly increasing, beginning 4,18,44,85. Thus for r=1,2,3 the coefficient is 5+r, for r=4 there is an asymptotic tie between ranks 2 and 3, for 4<r<18 the coefficient is (14+r)/2, and so on. The exact ties at finite H are resolved by the endpoint algorithm, not by rounding this leading coefficient. For large r the preferred rank scales (3r/2)^(1/3).

The former fixed-depth cubic bound has become a linear bound in the hidden center height, by changing the translation geometry rather than weakening the center constraint. For example with D=0,u=H, rank two at heights 2H,H suffices. The minimal invariant bank is a single cyclic translation of order p^H, the whole scalar center has order p^H and none of it appears in abelianization; the resulting order is (1−1/p)^2 p^((5+r)H). This is an actual finite affine group, not a claim that a given ordinary-Aut iteration chooses this optimal depth.

Archive links: the [two triangular tournament tilings](shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md) give the x² directional charge; the [split-center higher exponent seam](euler-split-center-higher-exponent-heisenberg.md) distinguishes available depth from retained bracket digits; the [f/g tetrahedron](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) keeps scale and remainder independent. Here the minimum-order solution changes the scale itself and pays exact endpoint carry cost instead of forcing the same Ferrers cuts on both readings.