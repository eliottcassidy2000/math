# One degree-preserving jet repairs every rational unit slope at a fixed Roth prime

**Exact symbolic chart repair, with no rebasings.** At a good odd prime p>d let F be homogeneous of degree d, with squarefree nonmonomial reduction. In the [first Roth graph carry](https://github.com/eliottcassidy2000/math/blob/ec8c4d652c2c4fc1090858aae2e91c238cdb8c05/research/absolute_shtuka_roth_first_witt_carry_projective_slope_exact_locus_20261215.md), write C_F=Y^{dp}H(X/Y). For each 0≤j≤d form the diagonal Hasse operator E_j=X^j ∂_X^{[j]}. There are coefficients b₀,…,b_d∈Fp so that the single marked output

  C* = Σ_j b_j E_j C_F

generates the full symbolic slope lattice over the powered heads after localizing at any nonzero rational slope, *all at the same time*. This retains the two named axes and does not increase any weighted monomial bound on C_F. It does not say that C* can be produced as an output row by the released filtration.

## Proof

For a monomial XⁱYᵏ, E_j acts by multiplication by binom(i,j). Thus it preserves both axis ideals to every order, the given monomial support up to deletion, and every monomial weight cutoff. For 0<j<p it kills any polynomial in the powered heads. Changing the integer lift F by pG therefore affects the chart output only by the base term b₀ G(Xᵖ,Yᵖ).

At a∈Fp× let e be the first exponent not divisible by p occurring in H(a+u), u=X/Y−a. [Exact contact formula at the Roth centers](https://github.com/eliottcassidy2000/math/blob/fa8c6f38ebae1fa998264a2f5d9cd42cf5e3692a/research/absolute_shtuka_roth_first_carry_rational_centers_local_smith_20261215.md) gives e=1 at a root, and otherwise e=1+ord_{t=a}(t f'(t)−c f(t))≤d+1, with c=a f'(a)/f(a). In all cases p∤e. In slope coordinates E_j=t^j ∂_t^{[j]}. Subtract the powers u^{kp} from H, as elements of the base. For j=e−1≤d, the surviving coefficient of u in E_j H(a+u) is exactly a^{e−1} e [uᵉ]H(a+u), a unit. For j<e−1 it is zero. This proves both the local repair and minimal order among the displayed diagonal jet operations (indeed among their lower-index combinations, even with base-ring coefficients).

For each of the p−1 nonzero rational slopes, the bad choices of b are therefore one proper linear hyperplane in Fp^{d+1}. Their union contains at most (p−1)p^d<p^{d+1} points. Choose one b outside it. The [carry chart determinant criterion](https://github.com/eliottcassidy2000/math/blob/ec8c4d652c2c4fc1090858aae2e91c238cdb8c05/research/absolute_shtuka_roth_first_witt_carry_projective_slope_exact_locus_20261215.md) applies to the resulting H*, whose derivative is nonzero at every a. Equivalently, the powered-head algebra with C* is the full slope algebra over the open set obtained by removing the *non-rational or axis* derivative failures; it includes every original rational torus evaluation. The choice is made after p and F, but before picking a slope.

For p=5 and f=(t−1)^4+1 at a=1, the original contact e=4 means E₃ is the first repair: E₀,E₁,E₂ cannot do it. For f=t⁴+1 over F₅, every unit slope has e=2; E₁ alone repairs them all.

## Source test

This repairs the symbolic chart while keeping the marked axes fixed, unlike an auxiliary linear change of frame. But E_j acts on the *raw-head dependence of a specified intercept*. It is not simply an ordinary derivative of the independent output symbol Z₁. To claim a terminal upgrade one must show that the published operations realize the marked jet of the graph relation while keeping its required branch memberships and output weight cap. Monomial degree control by itself does not prove that compatibility, and the common-before-p problem is open.

Archive routes: [componentwise Witt derivative budget](https://github.com/eliottcassidy2000/abstract-structures/commit/6a0f9eab86763b99a137249ea9eef88d1c902878), [marked tournament repair to square-rank prime knots](https://github.com/eliottcassidy2000/translations/commit/cdc46bd4678d23c283ab5844d89899261f56ed96) and [Newton repair geodesics](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023) suggest the diagonal operation and the exact least local cost. [Independent phase catalog](https://github.com/eliottcassidy2000/numerology/commit/ae82973c094d63cc5a1afaac62f49b5328085ca2). Compare [two fixed frames](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63031b41b9f7fdefdbd6dd8230fa5b622de49f5b/notes/first-roth-carry-marked-rational-fiber-and-two-integral-charts.md), which instead work before p for a specified input but can move the marked axes.
