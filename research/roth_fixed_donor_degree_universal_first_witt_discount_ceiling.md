# Fixed donor degree cannot pay for both Roth marks

The [linear-lane ceiling](https://github.com/eliottcassidy2000/absolute-shtuka/blob/29e04f3ffb7fdb28d4e565f82bb08e59bdc006e6/notes/roth-binomial-donor-linear-exact-discount-ceiling.md) extends to **every single donor degree**, including sums of products and irreducible donor forms. A homogeneous choice of nonlinear tails does not evade the obstruction. Cancellation between different donor degrees is a separate mechanism.

## Statement

Let F be an integral binary form of degree d≥2 whose reduction at p>d is squarefree with nonzero end coefficients. Work over a field of characteristic p, with the first two outputs z=F(x,y), w=G(x,y,u,v) of the [original length-two Witt graph](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116). Price x,y at a>0, u,v at pa, z at c with 0≤c<da, and w at pc. Write Δ=da−c.

Take a nonzero polynomial Q homogeneous of true degree N and of donor degree m (exactly m factors of u,v in each term). Write Q=F^r Q₀ with r maximal. Every graph presentation of Q, including arbitrary nonlinear use of z,w, costs at least aN−(r+m)Δ. In particular, a primitive Q with m>0 cannot use its donors to discount even the entire visible donor cost, much less an added axis factor.

## Proof: remaining donor powers separate the orders

Extend scalars to split F, put y=1 and f(T)=F(T,1). At a root ρ, write
```
G = A(T)u + B(T)v + C(T),     A=f′(T)^p,
C = (f_integral(T^p)−f_integral(T)^p)/p mod p,
S = u + (B/A)v.
```
Here A is a unit and ρ≠0. Differentiating the divided numerator before reduction gives C′(ρ)=ρ^(p−1) f′(ρ)^p≠0. Thus C/A has order ε equal to 0 or 1 at ρ (ε=1 for the clean binomial). Expand Q₀ uniquely as
```
Σ_(j=0)^m a_j(T) S^j v^(m−j).
```
On G=0, substitute S=−C/A. The terms now have different powers of the *remaining* donor v. Hence the exact normal order at ρ is min_j(ord_ρ(a_j)+jε), ignoring zero coefficients. At some branch at least one coefficient is a unit, since Q₀ is primitive and the triangular coordinate change on the donors is invertible there. At that branch the normal order is at most m, and the order of Q is at most r+m. This also proves a branch-by-branch exact contact formula and does not specialize either donor before computing it.

Now project any presentation onto true degree N, assigning true degrees 1,1,p,p,d,pd to x,y,u,v,z,w. This projection cannot raise the price. A monomial with output exponents i,j costs aN−Δ(i+pj). To save more than (r+m)Δ, every surviving term must either contain w or contain at least r+m+1 factors z. Substitution would put Q in (G,F^(r+m+1)), contradicting the exact normal-order test. Restriction to a splitting field was only used to disprove membership; in particular it implies the lower bound over the original field.

## Sharp sum which is not a product of donor-linear factors over the base

Take p=5, d=3, F=x³−y³. Let P=xyu−y²v and R=y²u−x²v. On F=0, y^10P/G and y^10R/G extend as the head polynomials 2y² and 2x², respectively, by comparing linear coefficients on each branch. Thus each of y^10P and y^10R admits a presentation wK+zL saving at least one Δ, as in the [named clearance test](https://github.com/eliottcassidy2000/math/blob/20ce449d0584d2cb4510f373303ece2f54abdeb9/research/roth_binomial_lowest_weight_vertical_lane_named_clearance.md). The sum y^20(P²+2R²) saves at least 2Δ by squaring those two presentations. It is primitive (at x=y=1 it is 3(u−v)²), so the new bound makes the saving exactly 2Δ. Over F₅(x,y), P and R are independent and −2 is nonsquare; P²+2R² does not factor into donor-linear expressions there.

## What it rules out, and what to check next

For F-primitive Q with both marked head factors explicitly retained, N≥6hp+pm at length two. At the balanced normalized endpoint a=λ/p, its cheapest price is at least 6hλ+m(pa−Δ), above the second-stage cap 4hλ there, since p>d and λ>0. The two marks and the cap are the ones in [M10391](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L36-L70). This is a restricted obstruction, not a claim about all actual weights, prior null rows, or terminal witnesses.

For mixed donor degrees the same coordinate change gives an exact *local* test: the coefficient of v^ℓ after imposing G=0 is the sum of a_(j+ℓ,j)(−C/A)^j over j. Different summands may now cancel. The graph output G itself illustrates why the homogeneous bound cannot extend unchanged: it mixes degree one with the degree-zero carry and spends p discounts. The remaining source question is whether an admissible mixed-degree combination can exploit such cancellation without merely reproducing the graph relation, and at the same time retain both bounded branch presentations and nonzero evaluation.

The [marked staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) separates admissible support from degree price. The [vertical Smith calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e940640c4de4a31d592719cdb4628d26594ce132/notes/roth-binomial-vertical-smith-euclidean-spectrum.md) instead measures what axis localization hides. Neither substitutes for the two bounded source tests.
