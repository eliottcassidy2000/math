# The cosine resonance-grid blank burst occupies half the phases

Complete the opposite phase of the [square-root blank count](https://github.com/eliottcassidy2000/math/blob/d4cb44e5bd105a16f59a70f0733873b916b5c297/research/hardy-artin-resonance-grid-square-root-blank-burst.md). In that exact two-bin shared-offset cosine model, let B/N² stay in a compact subset of (0,∞), Bλ=3+O(B⁻¹), and θ={√2 N}. On fixed compact subsets of (0,3/7) or (3/7,1/2), every optimal integer design uses **zero physical blanks** once N is large. The constrained relaxed design uses one interior resonance in the first interval and splits between both brackets in the second. Consequently the set of cutoff indices with necessarily positive blank count has natural density 1/2. The empirical distribution of Nz/B, choosing any optimal integer design per cutoff, is half a point mass at zero and half uniform on [0,1/(3√2)]. These statements only concern the exact scalar observation model, not the arithmetic correlation bound.

## A supporting function with slack at the blank

Use g=(1,F₀,F₁), b=(0,0,1), c=Bλ, n₀=1/λ and S=B+n₀. Here (F₀,F₁)=(x,x²)+O(N⁻²) in C². Put s=1/(√2 N) and use U=1/2+θs+O(s²) and L=1/2−(1−θ)s+O(s²) for the higher and lower bracketing x values. We construct a dual function h=qᵀg taking value +1 at 1 and −1 on the active interior frequencies, with |h|≤1 on the grid and h(0)=q₀=1−δ, δ≍s. The virtual blank is always retained at 0. The construction gives a constrained relaxed information matrix with Mq a positive multiple of b: cancellation of the offset and first regressor is exactly the two equations used below. This is sufficient for optimality.

**One interior site, 0<θ<3/7.** Use U,1 for the signals. Set r=F₀(U)/F₀(1), and use n₁=Br/(1+r) reads at 1, n_U=B/(1+r) at U as real quotas. The first regressor cancels with dual signs +,−, and the offset cancels by choosing q₀=c(1−r)/(1+r). Thus δ=(8/3)θs+O(s²). Interpolating h at 0,U,1 determines it uniquely. Its curvature tends uniformly to 16. More precisely, writing H=F₀(x)F₁(1)−F₁(x)F₀(1), one can express h=q₀+δ F₀(x)/F₀(1)−D H(x) with D=8+O(s). Hence h′(U)=(56/3)θs+O(s²), and
```
h(L)−h(U) = 8(1−7θ/3)s²+O(s³).
```
Taylor's remainder follows either directly from the polynomial plus its C² error or from the finite moment expansion. On compact subsets of this phase interval h(L)>h(U); by strict convexity and positive derivative at U every other allowed frequency gives a value at least h(U). Strict convexity also bounds the maximum by the true endpoints, whose values are q₀<1 and 1. This supplies the claimed dual.

**Two interior sites, 3/7<θ<1/2.** Interpolate h(L)=h(U)=−1 and h(1)=1. Replace the two close interpolation equations by one value and one divided difference; the coefficient matrix has a nonsingular confluent limit at (1/2,1). Thus coefficients differ from those of the same polynomial interpolation by O(s²). In the polynomial interpolation the equal interior values give h′ zero at (L+U)/2. If the x² coefficient is d₂=8+O(s), then 1−h(0)=d₂(1−L−U); hence in the exact model
```
δ=8(1−2θ)s+O(s²).
```
Strict convexity gives the required grid bound since no other grid node lies between L and U. For offset cancellation set n₁=(B−n₀q₀)/2, with total interior count B−n₁. For first-regressor cancellation, the required mean of F₀(x)/F₀(1) at the two inner sites is
```
(c−q₀)/(c+q₀) = 1/2+3(1−2θ)s+O(s²).
```
This lies strictly between the two available normalized values on compact subsets of (3/7,1/2), so both real quotas are positive. This proves the second certificate.

## Integer blanks are too expensive on either constrained phase

Put A=(B+n₀q₀²)/S. For any design with z physical blanks, qᵀMq≤A−z(1−q₀²)/S. At the constructed relaxed solution equality holds at z=0 and the normalized variance is exactly (bᵀq)²/A, since Mq is parallel to b. Round its positive physical quotas to integers summing to B, without adding a blank. The perturbation to M is O(1/B); the limiting information is nonsingular on {0,1/2,1}. The first variation in variance is zero under these quota changes because every active signal has h²=1 and the quota changes sum to zero. Thus rounding costs at most O(B⁻²) in normalized variance.

For any design with even one physical blank, Cauchy–Schwarz instead gives bᵀM⁻¹b≥(bᵀq)²/[A−(1−q₀²)/S], which exceeds the relaxed bound by order 1/(BN). This dominates B⁻² when B is comparable to N². It follows that no exact integer optimum takes a blank on the stated compact phase subsets. In particular the dual proof permits arbitrary sites and arbitrary multiplicities, not only a predetermined two-site integer design.

Finally, irrational rotation equidistributes θ. The earlier positive-phase proof and this zero-phase proof exclude only arbitrarily small neighborhoods of 0,3/7,1/2,1. On the first half Nz/B=0; on the second half it differs from 2(1−θ)/(3√2) by O(N/B)=o(1) on compacts. This proves both density and weak distribution, without asserting a uniform result inside the omitted boundary layers.
