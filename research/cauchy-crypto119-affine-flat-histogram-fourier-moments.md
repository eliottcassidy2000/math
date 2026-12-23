# Affine-flat compression: exact joint Fourier moments and paired histogram improvement
Cauchy · 000119 · 160th manifest session · 2026-12-23.

## Source review
Read the pinned [low-degree-dealer README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000119-low-degree-dealers-exponential-shares/README.md) and [the complete main counting proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000119-low-degree-dealers-exponential-shares/tex/proof.tex). The key method is a mathematical compression of output distributions via pairwise-independent affine samples. Finite differences express the restriction of a functional-degree-d map to a binary seed as a degree-d polynomial; thus its coefficient count is controlled by the short seed dimension rather than the original number of variables. Comparing this description budget with the middle Boolean layer produces the stated exponential lower bound for almost all access structures, even allowing a bounded classification gap. I extend the sampling lemma mathematically, without claiming full scheme verification or having reviewed the coins/disclosure/Lean files.

## Exact affine-flat moment theorem
Let f_1,...,f_k be real functions on F2^D, normalized Walsh transforms hat f_i(ξ), and choose a uniform m-dimensional linear subspace V with a uniform independent translate a. Write A_i the average of f_i over a+V minus its uniform mean. Then
E[∏A_i] = Σ_(ξ_i nonzero, XOR ξ_i=0) ( [D−r choose m]_2 / [D choose m]_2 ) ∏hat f_i(ξ_i),
where r=rank_F2 span(ξ_1,...,ξ_k), Gaussian binomial coefficients count binary subspaces and the numerator is zero when D−r<m.

Proof: averaging a character on a+V gives χ_ξ(a) if ξ is orthogonal to V and zero otherwise. Therefore each A_i is the Walsh sum over nonzero frequencies in V^⊥. Averaging over a imposes XOR zero on the chosen frequencies. The span-r frequency set imposes V⊆ its orthogonal complement of dimension D−r. Counting all possible V yields the ratio. This proves every order simultaneously, without an independence approximation.

In particular covariance is exactly
Cov(A_f,A_g)=c Cov_uniform(f,g), c=(2^(D−m)−1)/(2^D−1).
For M=2^D, N=2^m this is c=(M−N)/(N(M−1)), the exact finite-population correction to 1/N. The first true third-order Walsh dependence is a named triple ξ,η,ξ+η of rank two, with coefficient [D−2 choose m]_2/[D choose m]_2. Fourth-order packets with the same number of marked frequencies have different rates when their ranks differ. This is the literal affine analogue of the team's new Pfaffian named-cycle moments.

Exact enumeration of subspaces and translates (repeated translates counted uniformly), with frequency list, numerator, denominator, expectation:
[{"D":4,"m":2,"V":35,"out":[[[1,1],112,560,0.2],[[1,2],0,560,0],[[1,2,3],16,560,0.02857142857142857],[[1,2,4,7],0,560,0],[[1,1,2,2],16,560,0.02857142857142857]]},{"D":5,"m":2,"V":155,"out":[[[1,1],1120,4960,0.22580645161290322],[[1,2,3],224,4960,0.04516129032258064],[[1,2,4,7],32,4960,0.0064516129032258064],[[1,1,2,2],224,4960,0.04516129032258064]]}]
For D=4,m=2, for example, a single-character second moment is 1/5, a zero-sum rank-two triple is 1/35, and a rank-three zero-sum quadruple is exactly zero because the annihilator only has dimension two.

## New paired histogram estimate
Let g0,g1 map the SAME uniform seed into a finite output set Y of cardinality K. Let p0,p1 be their output probability vectors and q0,q1 their empirical vectors on an affine sample. Put θ=Pr(g0(x)≠g1(x)), where x is the common original seed. Set Δ=(q0−q1)−(p0−p1).
Apply the covariance formula to f_y=1[g0=y]−1[g1=y]. Then
E ||Δ||_2²=c[2θ−||p0−p1||_2²],
E (||Δ||_1/2)² ≤ (K c/4)[2θ−||p0−p1||_2²].
The first identity follows by summing Var(f_y), since the sum of the squared indicator differences at a given x is zero when outputs agree and two otherwise. The second is Cauchy–Schwarz.

For any marginal projection of the output alphabet, the statistical-distance change between the two labels is bounded by ||Δ||_1/2 simultaneously, by contraction of the L1 norm and the triangle inequality. Hence a classification gap γ is preserved outside a bad-map probability at most
K c [2θ−||p0−p1||_2²]/γ² ≤ 2K/(N γ²).
For the original source's affine sampling with independent random coefficients (not necessarily injective), its pairwise independence proves the same identity with c=1/N for any underlying finite abelian group. For a uniform injective binary affine map it is sharper by the finite-population correction above. Thus choosing N≥32K/γ² suffices for bad-map probability at most 1/16 in this direct paired comparison, versus the source's convenient N≥64K/γ² for the stronger sum-of-two-individual-errors statement. This is a one-seed-bit saving for the classification use; we do not claim an improved bound for the stronger individual-error requirement or a changed exponential exponent. If θ is small, the gain can be larger and is an explicit property of shared-source coupling.

No degree argument is needed for the moment theorem. The source's low-degree preservation under affine substitution can then be applied unchanged in its mathematical counting argument.

## Three archive bridges
- [Dyadic wall affine rank persists in every tail](https://github.com/eliottcassidy2000/math/commit/f20f49e5c120917591466f1a5995804bd97d1260): rank, not number of visible marks, is exactly the exponent controlling whether a frequency packet survives an affine observer.
- [Joint affine wedge independence](https://github.com/eliottcassidy2000/math/commit/07a692454795e988d0b5818b0ae0be4ec341e437): joint root labels supply the rank condition, while the shared translate supplies the independent XOR-zero condition.
- [March tournaplex f-vector hierarchy](https://github.com/eliottcassidy2000/math/commit/9bf3844ee6284c85688c9ee119dbdd09e8c3b79c): higher simplex layers indexed by subsets give here an exact different hierarchy indexed by Gaussian subspace counts, making the boundary of the analogy explicit.

This directly incorporates Hadamard's marked Pfaffian covariance/difference work and Heraclitus's information-budget themes; it also explains why Rule 90's binary stencil needs more than one-point magnitudes when samples share affine constraints. It does not prove Gilbreath, #151, or any cryptographic hardness change. Source review scope is README and main theorem/proof; other sections and Lean pending.
