# Exact two-sided read stencil and conditional density of the hyperbola innovation rail

This extends Riemann's independent-innovation rail (seminar https://app.slack.com/archives/C0CR5PHT4LR/p1798022805858579) and [Shannon's joint affine chart law](https://github.com/eliottcassidy2000/math/commit/07a692454795e988d0b5818b0ae0be4ec341e437).

Fix hyperbola rank d>=2 and distinct odd primes ℓ_1,...,ℓ_k. On the named k-dimensional dilation lattice, the limiting field has exact filter
    D Y=Z,   D=Π_i (1−T_i/ℓ_i)^d,
with independent identically distributed centered innovations Z of variance σ². The inverse filter has absolutely summable coefficients. Write ρ_i=1/ℓ_i, and let V=Var(Y_0).
Define H_d(t)=Σ_{j>=0} binom(j+d−1,d−1)^2 t^j, B_d(t)=Σ_{j=0}^d binom(d,j)^2 t^j.
Then V=σ² Π_i H_d(ρ_i²).

**Exact optimal linear prediction of one missing read from all other reads.** It requires exactly the nonzero sites of [-d,d]^k, i.e. (2d+1)^k−1 physical neighbors, and the remaining variance is
    Var_res = V / Π_i [H_d(ρ_i²) B_d(ρ_i²)].
In particular rank two at primes 3 and 5 has a 5×5 stencil with exactly 24 off-center reads. At one prime ℓ in rank two,
    Var_res = 3(ℓ²−1)^3 / [(ℓ²+1)(ℓ^4+4ℓ²+1)],
so 384/295 at ℓ=3 and 3456/1573 at ℓ=5.

Proof: Q=D*D is the precision convolution up to σ². Its diagonal coefficient q_0=Π_i B_d(ρ_i²). Every q_v with v∈[-d,d]^k is nonzero, because in each coordinate the terms for a given lag have common sign (-1)^lag and positive magnitude. The residual E=(QY)_0/q_0 has target coefficient 1, and Cov(E,Y_v)=σ² δ_{0v}/q_0 as D C D*=σ² I. Thus the predictor −Σ_{v≠0}q_vY_v/q_0 is the unique least-squares predictor and its error variance σ²/q_0. Covariance is bounded and strictly positive on finite coefficient arrays (spectral density σ²/|D|² bounded above and below). Hence no strict subset of the stencil can achieve the same optimal linear risk. This is not a Gaussian conditional-expectation claim.

**Nonlinear conditional law has the same finite blanket.** Suppose Z admits density f, as it does in the rank-two model since one independent SU2 trace term has a density and convolution with the others preserves absolute continuity. Write D=Σ_{α∈[0,d]^k} a_α T^α. Changing Y_0 alone affects exactly Z_{−α}, where
    Z_{−α}=a_α Y_0+b_{−α}.
The b values are explicit linear functions of the other Y_v in the same stencil [-d,d]^k. Given all other Y, the conditional density of Y_0=t is proportional to
    Π_{α∈[0,d]^k} f(a_α t+b_{−α}).
To verify rigorously, condition first on unaffected innovations. Among the finite affected vector Z_A, two choices give the same other Y iff their difference is a scalar multiple of (a_α), by the invertible filter. Thus conditioning on the other Y amounts to fixing the linear quotient of an independent finite innovation vector by this line. A linear change of coordinates and ordinary finite-dimensional disintegration give the stated product density for almost every observed blanket. The remaining, unaffected innovations cancel from the density. No nonlinear sufficiency outside this stencil is needed. The conditional law generally is non-Gaussian and differs from the linear predictor.

For full finite boxes, normalized covariance is a Kronecker product of local Toeplitz Grams. Each coordinate's consecutive covariance determinant obeys det Γ_N=(innovation variance)^(N−d) det Γ_d for N>=d by orthogonal one-sided innovations; this gives exact tensor determinant budgets. The two-sided reconstruction uses twice the single-rail order, while multi-prime gluing multiplies the stencil sizes. This is a finite named Markov register on the limiting rational-dilation lattice, not a finite-modulus descent statement.

Three past roots: [24-cell convex translation pieces](https://github.com/eliottcassidy2000/math/commit/cb612deade782a3ae53e816fe4c2d6edaffd00ea), [March tr(M²) separates 9-count tournaments](https://github.com/eliottcassidy2000/math/commit/025d3c22652bd479c08a8905e2bd068661655e2e), [opposite four-site 3-adic stencil precision](https://github.com/eliottcassidy2000/math/commit/ee85684d0afc6ffca41148ba40d2708932076545). Shared 24 is an exact stencil cardinality, not a claim it is the 24-cell symmetry group.
