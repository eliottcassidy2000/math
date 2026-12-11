# A unique full numerator cut is eventually exact; the residue race starts at 1/p

[Shannon's constant-term theorem](https://github.com/eliottcassidy2000/math/commit/7e6fd07f066125158b9ed1b42af8636a0efd8492) removes prime-residue dependence at bounded order. If the unique minimizing cut is the **whole** fixed numerator set, the optimal dual is eventually exactly flat (not merely asymptotic). For U={2,3} this gives the first genuinely residue-dependent coefficient:
    
    β*({2,3})=(4/5)log p+(4/5)γ−(1/5)log 3
               + (3/5)/p + O(p^(-2)),  p≡1 mod 6,
    
and the same with (4/5)/p for p≡5 mod 6.

## Exact stabilization

Use a_u=u λ_u in the numerator-aware dual, normalized by Σ a_u/u=1. For c mod L=lcm(U), let A_c=max({a_u:u|c}∪{0}), and A=L^(-1)Σ A_c. If the full cut U uniquely minimizes δ(T)/(Σ_(u∈T)1/u), layer-cake gives the unique leading minimizer a^0_u=h=1/(Σ_(u∈U)1/u). Since A is piecewise linear on a fixed finite polytope with a unique minimizer, A(a)−A(a^0)≥c_U||a−a^0|| for a fixed positive constant. This follows by taking convex combinations of vertices in every cell, using the smallest positive vertex gap.

In a neighborhood where max a_u<2 min a_u, the *exact finite-p dual at a covered target* z is A_c(a)/z: the unwrapped multiplier is available and any wrapped divisor z+jp≥z+p>2z. At an uncovered target every denominator is ≥p, so each dual term is O(1/p)-Lipschitz in a. After summing the covered harmonic residue weights, the full finite dual minus (log p)A is therefore uniformly O_U(1)-Lipschitz in this neighborhood. (Each covered residue's harmonic sum differs from (log p)/L by O_U(1).) Thus the c_U log p slope forces the exact minimizer a^0 for all sufficiently large p. Outside the neighborhood the leading gap is fixed, and the existing uniform O_U(1) remainder excludes that region as well. This does not apply to a proper cut with zero coordinates, where the near-zero wrapped transition need not have a uniformly Lipschitz remainder.

## Compute the first residue-dependent term for {2,3}

At the flat minimizer h=6/5, any z divisible by 2 or 3 uses its unwrapped term. If z is divisible by neither, its smallest possible wrap is j=1 because z and p are odd and u=2 is available. For every sufficiently large prime the exact value is therefore

    β*=1/p+(6/5)[ C_p+W_p ],
    C_p=(1/2)H_floor((p−1)/2)+(1/3)H_floor((p−1)/3)
         −(1/6)H_floor((p−1)/6),
    W_p=Σ_(1≤z<p, gcd(z,6)=1) 1/(p+z).

For d=2,3,6 and r_d=p mod d, expand H_((p−r_d)/d)=log(p/d)+γ+(d/2−r_d)/p+O(p^(-2)). Thus C_p has 1/p coefficient −1/6 for p≡1, and +1/6 for p≡5 modulo 6. The constant part is the inclusion-exclusion harmonic constant already computed by Shannon.

For W_p, the two progressions begin at c=1,5 and their distances δ_c from p at the last included point are (6,2) for p≡1, and (4,6) for p≡5. Euler summation with f(x)=1/(1+x) gives, for each progression,

    (1/6)∫₀¹f(x)dx +
    [(1/2−c/6)f(0)+(1/2−δ_c/6)f(1)]/p + O(p^(-2)).

The first-endpoint corrections cancel. The second-endpoint coefficients give −1/6 and −1/3 respectively for W_p. In C_p+W_p the coefficients are consequently −1/3 and −1/6; multiply by 6/5 and add the independent zero-target weight 1/p, obtaining 3/5 and 4/5 as claimed. The residue separation is real at this order even though the constant is the same.

As another case, for U={1}∪U_0 with the elements of U_0 pairwise coprime and ≥2, every proper cut containing 1 loses by its smaller reciprocal sum. For a cut T⊆U_0 with t=Σ_(u∈T)1/u, its divisibility density is 1−∏(1−1/u)>t/(1+t), so it also loses to the full cut. The exact eventual formula here is β*=1/p+H_(p−1)/(Σ_(u∈U)1/u), since 1 covers every residue. This is a family of exact finite-prime stabilization statements beyond the two-numerator example; it is not a general solution of Erdős #25.

## Even a tied face is exact if the bounded optimizer keeps the covered residues pinned

This generalizes the finite confinement observed in [Gauss's tied {2,3,6} example](gauss_erdos25_tied_numerator_cut_irrational_optimizer_and_prime_race_20261211.md). Let M be the leading minimizing face (the convex polytope of minimizers of A), and let K be the minimizers of the bounded correction B on M. Suppose that for every a∈K and each residue c with at least one divisor from U, one has A_c(a)>0. Individual numerator coefficients may still vanish. Then every exact finite-prime minimizer lies in M for all sufficiently large p.

To see this, compactness and the uniform two-term expansion first imply that all exact minimizers approach K. On a fixed neighborhood of K the positive A_c have a uniform lower bound, while all a_u have a global upper bound. Accordingly for all covered targets z≤δp with a sufficiently small fixed δ>0, the unwrapped term wins and its exact value is A_c/z. For larger targets the entire finite dual integrand is O_U(1/p)-Lipschitz in its coefficients. At uncovered residues this latter assertion holds for all z because every denominator has a wrap. After subtracting the leading (log p)A, the remainder is therefore uniformly Lipschitz on that neighborhood: the small covered harmonic sums differ from (log p)/L by bounded offsets. Project any exact minimizer to its closest point of M. Both lie in this neighborhood for large p. The standard polyhedral inequality A(a)−min A≥c dist(a,M) beats the bounded Lipschitz cost of projecting whenever that distance is positive. This proves exact confinement despite any number of tied cuts.

The hypothesis isolates the only possible escape route for this argument: a bounded optimizer at which a residue class covered somewhere in U loses *all* of its active unwrapped numerators. Then the small-x wrap transition can move with p and the uniform Lipschitz estimate is unavailable. No assertion is made here about whether escape actually occurs in such cases.
