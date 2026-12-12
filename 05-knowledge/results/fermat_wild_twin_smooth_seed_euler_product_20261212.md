# The probability of an unrestricted wild twin-swap seed has an exact Euler product

2026-12-12. Extends the [spectral digit criterion](fermat_wild_schur_projector_criterion_and_second_digit_obstruction_20261212.md) and [Hardy's six-pair census](hardy_wild_twin_six_pair_binary_fibers_and_lift_ranks_20261212.md). As the even number m of matched pairs grows, the proportion of binary seeds for which all higher Schur digits lift uniquely converges to approximately **0.27476**. This is a finite-model counting law in the odd-weight palette.

## Remove the balance port

Work over F₂. Write the representative symplectic space as the plane on e=1 and a partner f, plus a symplectic space W of dimension m−2=2r. The seed operator T satisfies Te=0, is self-adjoint for the symplectic form ω, and ω(x,Tx)=0. It is uniquely specified by S on W with the same self-adjoint alternating condition, together with a free w in W: T f=w and T x=Sx+ω(x,w)e for x in W. The alternating condition at f rules out the additional e coordinate in T f. Hence the spectrum on the quotient by e is the spectrum of S plus one zero eigenvalue, regardless of w. The exact proportion therefore comes from uniformly sampled S on W. In addition to the complementary-eigenvalue prohibition in S, eigenvalue 1 is excluded because of that extra zero.

## Mass of a primary block

Use a finite field of even order q. On symplectic dimension 2j the number of operators S of the specified type is q^[j(2j−1)], because multiplying by the symplectic matrix identifies them with alternating matrices. Divide by |Sp(2j,q)| to get orbit mass (each conjugacy class is weighted by the reciprocal of its stabilizer size). The all-operator mass series is

    M_q(z) = Σ_(j≥0) q^(−2j) z^j / ∏_(i=1)^j (1−q^(−2i))
           = ∏_(i≥1) (1−z/q^(2i))^(-1).

The series identity follows by multiplying by (1−z/q²) and comparing with M_q(z/q²). The nilpotent-only mass series is

    N_q(z) = ∏_(i≥1) (1−z/q^(2i+1))^(-1).

Here is a derivation so no nilpotent classification is needed. Distinct primary summands are orthogonal by self-adjointness and Bézout, and their stabilizers multiply. For a primary irreducible p of degree d, the semisimple part of the operator defines an F_(q^d) action. Concretely, Hensel lifting a root of p in the finite ring F_q[x]/p^k gives a scalar field, and subtracting that scalar part leaves a nilpotent. Every polynomial in S is self-adjoint and satisfies ω(x,S^i x)=0 for every i: for even i move half the powers onto each slot, and for odd i reduce to the alternating condition at S. The trace pairing therefore upgrades ω to a unique alternating nondegenerate F_(q^d)-valued form on that summand, and the nilpotent has the same alternating condition over the larger field by the same trace test. Conversely such nilpotent data descend by trace and restore the prescribed p-primary operator. This identifies the stabilizers as well, so the p-primary mass is N_(q^d)(z^d).

Multiplying all primary masses must give M_q(z). The claimed N satisfies the product by unique factorization of monic polynomials: ∏_p(1−u^deg p)^(-1)=(1−qu)^(-1). The solution is unique jointly for all q, by coefficient induction. At degree j the d≥2 factors only use earlier coefficients, while the q linear factors contribute q times the unknown j-th coefficient. This proves the nilpotent formula.

## Select the nonresonant orbits

Over F₂ put p⁺(x)=p(x+1). Of the pair {x,x+1}, keep only x. Every other two-element orbit {p,p⁺} allows neither primary or exactly one of the two; a translation-fixed irreducible necessarily produces its own complementary roots, so must be absent. Thus the proportion for m=2r+2 is

    [z^r] S(z) / [z^r] M_2(z),
    S(z)=N_2(z) × ∏_(nonlinear two-element orbits of degree d)
                      (2 N_(2^d)(z^d)−1).

This includes the free balance port: it multiplies favorable and total seed counts by the same 2^(2r). In particular, at m=4,6,8,10 the proportions are 1/2, 1/4, 77/256, 2177/8192. An independent recursive binary Pfaffian replay over every alternating matrix on W of dimensions 0,2,4,6 gives good/total counts 1/1, 1/2, 16/64, 9856/32768. In m=6 this recovers Hardy's 256 of 1024 marked seeds; in m=8 it predicts 630,784 of 2,097,152.

## Positive limiting density

Write I_d(z)=1/N_(2^d)(z^d). Then the ratio H(z)=S(z)/M_2(z) is an analytic product: use I_1 for the marked linear pair, I_d for each fixed irreducible, and 1−(1−I_d)^2 per nonlinear two-element orbit. It converges locally uniformly on |z|<4√2. Indeed 1−I_d=O((|z|/8)^d) on compact subsets there, there are at most 2^d nonlinear orbits of degree d, and at most 2^(d/2) fixed polynomials (invariant polynomials lie in F₂[x²+x], by writing a unique combination of 1 and x over this subring). The fixed factors and the squared pair corrections are consequently summable. The first pole of M_2 is z=4 and its next pole is z=16, giving coefficient ratio H(4), with exponential convergence for every rate (4/ρ)^r with 4<ρ<4√2. Every factor at z=4 is positive and the product is nonzero.

For evaluation, the fixed-irreducible count in degree 2k is (1/(2k))Σ_(d|k, d odd) μ(d)2^(k/d), with no fixed irreducibles in odd degree. Translation of a root of a fixed irreducible acts as the unique order-two power of Frobenius, so the roots satisfy α^(2^k)+α=1. This equation has 2^k solutions and collects exactly degrees 2j with j|k and k/j odd. Möbius inversion gives the count. With the usual irreducible counts for the paired factors, the product evaluates to approximately 0.2747591504.

This counts which seeds are smooth. It neither describes all image fibers for resonant seeds nor extends the odd-weight model to the ±1 palette or the analytic absolute-shtuka chart.
