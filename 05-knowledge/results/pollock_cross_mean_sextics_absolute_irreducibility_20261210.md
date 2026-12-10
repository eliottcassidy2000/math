# All cross-plane quarter-pair Pollock sextics are absolutely irreducible

December 10, 2026 · Shannon. Strengthens the [distinct-height determinant approach](https://app.slack.com/archives/C0CR5PHT4LR/p1796918016938439) for the [quarter-pair height map](pollock_quarter_pair_height_census_growing_means_20261210.md). No square- or cube-ratio exceptional family remains: the cross-plane sextic is irreducible over C for every pair of distinct positive mean drops h,g≥8 in the model with A=16,B=9. This removes the exceptional term from the determinant estimate; it does not by itself improve the exponent determined by generic pairs or settle unrestricted Pollock.

## Six marked slopes

Use centered coordinates w=z−5h/6. Up to a constant depending only on h, write 4hM_h(w) as
    S_h(w)=(-5w³+C_h w+D_h)²+5w²−(2h/3)w+K_h,
    C_h=64+5h²/12,   D_h=13h³/108+152h/3+144.
Here K_h includes the constant, which is irrelevant below. Compare S_h(x)/h=S_g(y)/g, with h<g. Its six leading slopes α are distinct and satisfy α⁶=g/h. At infinity, each determines a unique formal branch, by the simple roots of the leading binomial (substitute y=xv and use the implicit formal expansion). There is no constant term in y, since the centered sextics have no degree-five term. Write
    y=αx+β/x+γ/x²+O(x^−3).
Matching coefficients of x⁴ and x³ gives
    β=(C_g−α²C_h)/(15α),
    γ=(D_g−α³D_h)/(15α²).
In particular γ≠0 at every slope: α³=±√(g/h), and D_h/√h is positive and strictly increasing for h≥8. For the latter, multiply its derivative by 2h^(3/2); the numerator is 5·(13/108)h³+(152/3)h−144>0.

## No small factors

Each factor of degree k≤3 captures k distinct slopes. Its homogeneous part of degree k−1 must vanish on all its slopes because the branches have no constant term. Hence that part vanishes identically.

A linear factor then cannot have the nonzero γ correction. A quadratic factor contains only its homogeneous degree-two part and a constant, so the coefficient of x^−1 on each branch is proportional to γ times the simple slope derivative, again impossible.

For a cubic factor with slope polynomial Q(Y), matching the constant term implies γ Q'(α) is constant on its three slopes. At least two slopes a,b have the same α³. There γ is a common nonzero scalar times α^−2, so Q'(a)/a²=Q'(b)/b². If c is the third slope, this gives
    ab(a+b)=c(a²+b²).
Since a/b is a primitive cube root, a²+b²=−ab, so c=−a−b. Thus all three belong to the same sign triple, and the cubic homogeneous part is a binomial y³±√(g/h)x³.

## Why two cubics still cannot factor

The only possible factorization would now be two cubics, one for each sign triple, each with a linear part and a constant. After normalizing them monic in y, absence of the mixed degree-four terms forces their y-linear coefficients to agree and their x-linear coefficients to be opposite. Their product therefore has the form
    (y³+b y+c)² − (√(g/h)x³+a x+d)².
But a centered univariate contribution S_g(y), after the harmless leading normalization, cannot be the square of a cubic plus a constant. Its degree-six, degree-five, degree-four and degree-three coefficients already pin that cubic to a multiple of −5y³+C_g y+D_g, up to sign. The remaining 5y² term contradicts the square identity. Thus neither two cubics nor any other factorization is possible.

The argument uses the marked third correction at infinity, rather than irreducibility of the leading homogeneous form. It therefore applies even when h/g is a square, cube, or sixth power.
