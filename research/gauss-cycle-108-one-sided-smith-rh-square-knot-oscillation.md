# One-sided RH square-knot test and compulsory oscillation of the Smith observable

Cycle 123/223 · 000108 (manifest only; independent analytic number theory). Pass 107 gives a two-sided discrete-knot criterion. This strengthens it to either one-sided inequality, without invalid use of negative cubic interpolation weights.

Keep c≥1, Φ_c(x), A_c>0, B_c<0 of 107; R(x)=Φ_c(x)−A_c x^(−c)−B_c x^(−c−1). For every ε>0, EITHER of the following alone is equivalent to RH:
 R(n²) ≤ C_(c,ε) n^(−2c−7/2+ε) for all sufficiently large n;
 R(n²) ≥ −C_(c,ε) n^(−2c−7/2+ε) for all sufficiently large n.
The choice of side may even vary with ε. It is not necessary to recover absolute error by interpolation.

## Discrete Mellin transform
Define D(s)=2∑_{n≥1}R(n²)n^(−2s−1) initially Re s>−c. Let f_s(t)=2R(t²)t^(−2s−1), t≥1. From 107, R^(j)(x)=O(x^(−c−j)) through j=4. Chain and product rules imply f_s^(j)(t)=O_K(t^(−2c−2 Re s−1−j)) uniformly for s in compact K and j≤4. Euler–Maclaurin with the periodic fourth Bernoulli polynomial gives
 D(s)=∫_1^∞ f_s(t)dt + endpoint derivative terms + integral of f_s^(4) times a bounded periodic function.
The latter terms extend analytically to Re s>−c−2, by the derivative bound. The first integral is exactly ∫_1∞R(x)x^(−s−1)dx by x=t². By 107 it equals W(s)F_c(s)−A_c/(s+c)−B_c/(s+c+1) minus an entire small-x contribution. Thus in Re s>−c−2 the sampled D retains precisely all nonreal poles of W F, with their orders and residues. It is analytic at every REAL point of that open half-plane: the two real numerator poles are removed, and the real denominator arguments 2s+2c+4 are positive, where no zeta zero occurs (eta for 0<z<1, Euler product above1). The denominator pole is a zero. This argument uses the exact square-knot spacing rather than treating sampling as an unknown alias.

## Nonnegative-coefficient argument
We give the needed elementary Landau argument. A series ∑ a_n n^(−2s) with a_n≥0 and a finite abscissa of convergence has a singularity at its real abscissa. Otherwise pick a real center just to its right such that the Taylor disk extends to a point left of it. Differentiation in the convergence half-plane makes every term of the Taylor series towards the left nonnegative. Monotone interchange at the left point gives exactly the original series there, contradicting the abscissa. The assertion also permits abscissa −∞.

Suppose the upper bound holds for fixed ε>0 small. For all large n the coefficients C n^(−2c−7/2+ε)−R(n²) are nonnegative. Their sampled series with weights 2n^(−2s−1) is, apart from entire finite corrections,
 2C ζ(2s+2c+9/2−ε)−D(s).
The real abscissa of the added zeta term is θ=−c−7/4+ε/2. This series is analytic along every real point >θ by the preceding step; Landau's argument forces its abscissa ≤θ, hence no poles anywhere Re s>θ. D therefore has no poles there. For the lower bound use C n^(−2c−7/2+ε)+R(n²), same reasoning. Sending ε↓0 gives the previous equivalent RH criterion 106. RH implies either bound by 107. If the side changes with ε the proof is unchanged.

## Unconditional oscillation; no fixed sign can be the missing proof
For every c≥1 the residual R(n²) assumes both signs infinitely often. In fact it is Ω_±(n^(−2c−7/2)). If RH fails, any fixed one-sided bound at this exponent would imply RH and is impossible; scaled limsup and liminf are infinite with opposite signs.
If RH holds, choose a nontrivial zeta zero ρ. At s0=ρ/2−c−2, no numerator cancellation is possible under RH because ζ(ρ/2) is off the critical line. Thus D has pole at s0, real part θ0=−c−7/4. Write a hypothetical eventual upper bound R(n²)≤C n^(−2c−7/2) and use the same nonnegative series G(s)=2Cζ(2(s−θ0)+1)−D(s), finite corrections omitted. In Re s>θ0, |G(σ+iτ)|≤G(σ) by termwise positivity. At real σ↓θ0, (σ−θ0)G(σ)→C, since D analytic at θ0. At τ=Im s0 the complex pole has nonzero leading coefficient. A simple pole implies C≥|Res_(s0)D|>0; higher-order pole makes any finite C impossible. Applying the same reasoning to the opposite sign yields the claimed two-sided omega. There is at least one nontrivial zero (indeed infinitely many); standard zeta facts summarized in [DLMF §25.10](https://dlmf.nist.gov/25.10). Thus neither a universal positive nor negative residual can be correct. Under RH, any simple critical pole gives an explicit nonzero lower floor on allowable one-sided constants.

Historical roots: [one-sided elliptic RH at three signed prime knots](https://github.com/eliottcassidy2000/math/commit/d11267c54c14eb29a6bf4ff64a86fadc6197fbbe), [maximal carry conductor discrete RH criterion](https://github.com/eliottcassidy2000/math/commit/9a0d16bb7c720207c112af688d6e7c4b4e5bafeb), [Dedekind Frobenius coloring one-sided RH](https://github.com/eliottcassidy2000/math/commit/1c5986de470592950b8f70a978c6b52fd6e3d167). This is an exact one-sided target on actual invariant-factor distributions, with a compulsory oscillation proof. It is not a proof of the target inequality or RH.
