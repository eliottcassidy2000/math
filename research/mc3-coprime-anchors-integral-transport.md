# Two coprime MC3 returns: exact signed gluing and the remaining positive budget

This extends the [two-anchor succinct hardness and prime-second-anchor knapsack](https://github.com/eliottcassidy2000/math/blob/377e5b47f1f7c1d14f67510720a3822412823054/research/mc3-succinct-cycle-division-two-coprime-anchors-hardness.md). The [MC3 cycle division paper](https://arxiv.org/abs/2504.11943) measures the explicit input by vertex count. The theorem below is a sparse, binary, polynomial-time **signed lift** criterion, not a polynomial-time solution of the positive problem.

Let a,b be coprime and prescribe Y_a,Y_b, the first returns of an unknown cycle sum X under the a-th and b-th power maps. Write c_a(t),c_b(t) for their cycle multiplicities. Recycle the [marked gcd fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) without losing the order of the two anchors.

## Exact rectangle

For every common return length h, let D_h consist of all divisors d of a with gcd(a/d,h)=1, and E_h the analogous divisors e of b. Their smallest elements are d₀=gcd(a,h^K), e₀=gcd(b,h^K) for any K≥max(log₂a,log₂b). They divide all elements on their respective axes. Every quotient length is uniquely s=hde with (d,e) from the rectangle: d=gcd(a,s), e=gcd(b,s) and h=s/(de). The ordered power maps send it to d copies at length he and e copies at length hd. Thus the exact unknown is a table

    M[d,e]=de*x_(hde);
    row sum R_d = d*c_b(hd); column sum C_e=e*c_a(he);
    M[d,e] is a multiple of de.

For each prescribed cycle in Y_b, find its unique row by taking e=gcd(b,t) only when projecting toward the common return; more directly for a cycle t in Y_b take d=gcd(a,t), h=t/d. For Y_a take e=gcd(b,t), h=t/e. Incompatible reported lengths can equivalently be rejected by checking their row or column membership. No enumeration of the divisors of a,b is needed for the signed criterion.

## Signed theorem and positive refinement

A simultaneous signed integer lift exists exactly when in every h-channel the total row and column masses agree, each R_d is divisible by d e₀, and each C_e is divisible by d₀ e. The last two conditions are precisely separate integral liftability. Necessity follows by taking sums. For sufficiency use the row d₀ and column e₀: for d≠d₀ set M[d,e₀]=R_d, and for e≠e₀ set M[d₀,e]=C_e. Both prescriptions have exactly the required divisibility. Place R_(d₀)−Σ_(e≠e₀) C_e at the corner, possibly negative. The totals give the other corner equation and both terms are divisible by d₀e₀. This algorithm uses only named nonzero rows and columns and one base pair per h.

For nonnegative marginals the same solution is positive whenever the base row and base column masses together are at least the common total. In general, assigning the off-base block changes the corner by its total mass, subject to the nonnegative remaining row and column margins and to the edge denominations de. In particular all possible marginal-preserving adjustments use *rectangles*: for each off-base entry M[d,e], add M[d,e] to the base corner and subtract it from the other two corners. The four corner denominations are all divisors of de. Conversely these independent off-base coordinates generate all integral, marginal-zero adjustments. This gives an exact positive feasibility problem and an explicit basis of its signed kernel. Each signed basis element is the marked four-corner XOR analogy lifted to integer mass: the opposite changes cancel in both readouts while the joint entry survives.

The exact original equation (C_a+C_b)X=B can use this test after recovering Y_a,Y_b by the anchored fixed-point method and verifying their shifted sum is B, as in the prior note. When signed existence passes, the only extra question is whether these rectangle moves can distribute the deficits without a negative entry. In the established Subset Sum family a common signed X does exist on no-instances; positivity is the missing condition. For source Roth this demonstrates why a common signed chart alone cannot pay a simultaneous positive height constraint. It is not a claim about the actual Roth lattice or a new Lean verification.

Replay: 73,450 complete-coordinate tests for coprime anchors through 28 and common return lengths through 30. The signed construction follows directly from the displayed equations.
