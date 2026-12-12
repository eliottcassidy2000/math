# Joint fluctuations of Perron run traffic at fixed class sizes

Extend [the exact quotient saddle](https://github.com/eliottcassidy2000/math/commit/afca3dde1aa62777d34c307fe7d90fdc52ddaab9) and [Euler's traffic entropy identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797041091313539). Choose a path uniformly in the counted family of Hamiltonian paths through transitive classes, with fixed strongly connected quotient D and class proportions p_i=k_i/N bounded away from zero and tending to an interior limit. Record any finite vector of additive transition/run statistics F(i,j,m) of at most linear growth in the arriving run length m. Arbitrary marks of the first run of at most linear growth may be incorporated separately; their positive analytic generating functions alter only the prefactor. The centered path statistics divided by √N have a multivariate normal limit.

**Exact covariance kernel.** A real linear combination F has zero limiting variance if and only if, on all allowed i→j and m≥1,

    F(i,j,m) = c_j m + b(i) − b(j)

for some c,b. Thus the only blind directions are the specified class sizes and endpoint telescopes. In particular if one records every directed quotient edge traffic and the counts of the first L run lengths in every class, the limiting covariance has rank |E(D)|−r+1+rL. Only the familiar r−1 vertex-flow conservation directions are lost in this finite measurement. This statement includes periodic quotients.

## Tilt the coefficients, not the class sizes

For a scalar F put

    A_θ(z)_ij = D_ij Σ_(m≥1) exp(θ F(i,j,m)) z_j^m/m!,
    Φ(t,θ) = log ρ(A_θ(exp t)).

The first-run factors form the left vector, independently of the transitions, just as in the unmarked generating function. For real θ near zero the coefficients in every allowed entry remain positive at every m. The strict polytorus argument and the saddle coefficient calculation therefore still apply; at most linear F ensures analyticity locally in θ and z. The saddle t(θ) is smooth near zero: its equations Φ=0 and ∇_tΦ=αp have invertible Jacobian in (t,α), because the t-Hessian is positive definite on the tangent hyperplane at θ=0. Compactness gives a uniform neighborhood for p in a compact interior set. Write Λ(θ)=−p·t(θ). The tilted/untilted coefficient ratio has exponential factor exp(N(Λ(θ)−Λ(0))) with a continuous positive prefactor ratio and uniform relative error o(1). Evaluate it at θ=h/√N: Taylor expansion proves the Gaussian limit centered at NΛ'(0), using p=k/N, with variance Λ''(0). Applying this to all linear combinations gives the joint assertion.

## Finite calculation of the variance

At the unmarked saddle let ν=∇_tΦ, α=Σν_i. For a vector u constrained by ν·u+Φ_θ=0, let R_u(i,j,m)=F(i,j,m)+u_j m. Since differentiation of the boundary gives p·t'(0)=−Φ_θ/α, the Gaussian center per site is Φ_θ/α. Differentiate the normal equation in any tangent direction and then the boundary equation twice. The variance is

    Λ''(0) = (1/α) min_(ν·u+Φ_θ=0) (u,1)ᵀ (∇²_(t,θ) Φ) (u,1).

Indeed the minimizer is t'(0): the normal equation gives vanishing first variation in tangent directions, the unmarked t-Hessian is positive definite there, and the twice differentiated boundary gives the minimum value divided by α.

For a direct nullspace test, form the Perron walk at the unmarked saddle and, conditional on arriving at j, choose an independent positive Poisson(z_j) length. The constraint in the minimum says E R_u=0 under stationary traffic. The quadratic form is exactly

    E[(R_u(i,j,m)+b(j)−b(i))²],

where b solves b(i)=E[R_u+b(j) | i]. The solution exists and is unique up to constants by irreducibility. To see the identity without a local limit theorem, conjugate the tilted transfer to the stochastic Perron kernel. Its first differentiated right-eigenvector equation is this Poisson equation. Its second equation, averaged under the stationary law, gives the expectation of R_u²+2R_u b(j); this equals the displayed square by the first equation. This derivation needs no aperiodicity. The expression vanishes precisely if the coboundary identity holds on every edge and every length, since all have positive tilted probability. This gives the exact kernel with c=−u.

For the finite list of per-edge and per-length-count measurements through L, the mark is independent of m for m>L; hence c_j=0 in a null direction. The values at m≤L then force all its length-count coefficients to vanish, leaving only f(i,j)=b(i)−b(j). On a strongly connected r-class quotient the latter dimension is r−1, as claimed.

## Archive transfers

[Collatz content at a fixed run count](https://github.com/eliottcassidy2000/math/commit/9c4dffb44bdf8cab0ee6c961681072da1c69f450) suggested keeping physical run counts separate from endpoint equivalences. [Hidden Walsh conditional variance](https://github.com/eliottcassidy2000/math/commit/cc78d7331ae55c50a75e0c80622bd0a78b8e37a7) suggested reporting the rank and exact invisible directions, not only a scalar variance. [The TP2 bridge telescope](https://github.com/eliottcassidy2000/math/commit/82889f3828703a6153b32a86bae457c1f5358195) suggested making the endpoint terms cancel before testing genuine bulk fluctuations.
