# A sixth-power cutoff for bounded-height pinned Pollock formulas

The [individual quadratic cutoff and packet bound](https://github.com/eliottcassidy2000/math/blob/33708975edcc80597dcf9f62b199b0957d79653d/research/pollock-rational-section-nine-halves-and-packet-denominator.md) reduce every index at a sufficiently large candidate root to an integral value of an affine formula. The packet cutoff improves from order H¹² to **order H⁶**, by keeping the denominator of the *sum* of the cubes rather than cubing all four denominators.

Suppose each original rational index has integer numerator and denominator coefficients of magnitude at most H, and the fifth index is fixed at m. Beyond the individual cutoff, write the first four as

    ℓ_i(X)=(c_i X+b_i)/a_i,
    |c_i|≤H, |b_i|≤3H, 1≤a_i≤H.

At the candidate root m each ℓ_i(m) is integral. Put P=∏a_i. If Σℓ_i−4X is not identically zero, its cleared constant term has magnitude at most 12H⁴; since it vanishes at m>0 this already bounds m. Assume henceforth that the sum is an identity.

## Denominator compression lemma

Let α_i be rational slopes with integer sum, and q_i their reduced denominators. At each prime p, sort e_i=v_p(q_i) in descending order. If e_1>0 then e_1=e_2: a uniquely worst denominator could not cancel in the sum. Consequently the square of lcm(q_i) divides ∏q_i.

Also the denominator of Σα_i³ divides ∏q_i. With at least three maximal e_i=a, each cube has valuation ≥−3a and the product has valuation ≥3a. Otherwise precisely two slopes have maximal denominator, of exponent a; let b be the next highest exponent. Their sum has valuation at least −b, since the total slope sum is integral. Factor the sum of these two cubes as their sum times α_1²−α_1α_2+α_2². Its valuation is at least −b−2a; this likewise suffices since the product has exponent at least 2a+b. The other cube terms have valuations ≥−3b≥−2a−b.

Therefore if the ℓ_i take simultaneous integral values at one integer m, **PΣℓ_i(X)³ is an integer polynomial**. In the shifted variable T=X−m the intercepts are integers. The coefficient of T³ uses the cube-sum lemma, those of T² and T use the squared lcm, and the constant is integral. Translating back by the integer m keeps integral coefficients. This argument does not bound coefficients using the large shifted intercepts; it only uses the shift to prove integrality.

## Height bound

The cleared cube identity is

    P[Σℓ_i(X)³ − 5X³ − X] = 0,

because Σℓ_i=4X. It is not identically zero by the [5-adic affine obstruction](./hadamard-pollock-pinned-affine-five-adic-obstruction.md). In the original frame, each coefficient of (c_i X+b_i)³ is at most 27H³, and `P/a_i³=(∏_{j≠i} a_j)/a_i²≤H³`. Thus each cleared coefficient is at most 108H⁶+5H⁴≤113H⁶ in magnitude. Strip any powers of X; a nonzero integer root divides the resulting nonzero constant term. Hence **m≤113H⁶**, also dominating the exceptional small roots below the individual cutoff. This is a bound on fixed-coefficient formulas, not an upper bound on actual Pollock witnesses.

The structural reason is the one marked integral lift: two largest local denominator contributions must cancel in the linear comparison, and factorization makes that same pair pay less in the cubic comparison. Clearing each term separately would erase that saving.
