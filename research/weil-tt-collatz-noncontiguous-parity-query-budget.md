# Noncontiguous parity reads do not evade the reversible error bound

The [window proof](https://github.com/eliottcassidy2000/math/blob/8864b82e5e99f713116e99505ef3ae2c1305f74d/research/weil-collatz-tt-approximate-reversible-factor-error.md) assumed a mark h used the first n bits of the fair Collatz parity sequence. A general nonadaptive truth-table read does not have to use consecutive queries. **The same exact lower bound holds**, with n the number of queried sites and no dependence on their span:
```
ε ≥ (1−Σ_a μ_a²)/n,
```
where μ is the label law and ε is the one-step equivariance error for any injective label update F. The rare-word construction for contiguous sites still shows the sharp order. This is a fair-bit observation theorem, not a theorem on descent or prime gaps.

## Proof by translation classes

Write S for the fair one-way bit shift and A for the finite queried set, |A|=n≥1. In a real Hilbert space with one unit vector e_a per label, put f=e_h−μ, with μ=Σ_a μ_a e_a and V=E||f||²=1−Σ μ_a². Let Ue_a=e_(F(a)); injectivity makes U an isometry, including if it is not onto. For every positive d, define
```
C_d = E <f(S^d x), U^d f(x)>.
```
The event h(S^d x)=F^d(h(x)) contains the event that none of d one-step comparisons failed, so C_d≥1−dε−<μ,U^d μ>≥V−dε.

Expand f in the Walsh basis on A: f(x)=Σ_(∅≠B⊆A) v_B χ_B(x), χ_B the product of the signs at sites in B. Orthogonality says V=Σ||v_B||². Only pairs of supports related by translation by d survive in C_d. A translation class of nonempty supports contains at most n supports inside A, because their distinct minimum sites are in A. If g_B=||v_B||, then within a class of size t the sum over all unordered pairs of g_Bg_D is at most (t−1)/2 times Σ g_B², by 2xy≤x²+y². Since each unordered translated pair contributes to at most one positive d, the triangle inequality and isometry give
```
Σ_(d≥1) |C_d| ≤ (n−1)V/2.
```
Sum the earlier lower bounds for 1≤d≤n and compare: nV−ε n(n+1)/2≤(n−1)V/2. Rearranging gives the claimed exact inequality. If the Walsh supports actually used have at most t translates in any one class, the same proof substitutes t for n in the final bound, even when the mark reads more sites.

## What this compares

The [adaptive-column query-budget result](https://github.com/eliottcassidy2000/math/blob/dca8da71ba61123fa7036c76ecc0ce33fd7ffbe2/research/tt-adaptive-mask-query-budgets-delta-system.md) controls decoder queries as the *target bit varies*; here the same fixed finite read is shifted with *time*. The [mask category/measure card](https://github.com/eliottcassidy2000/abstract-structures/blob/92a897ca2fe32aae45b14e2073d599325bc9350e/abstract-concepts/adaptive-mask-category-versus-measure.md) records why the observer's information must be specified before taking a probability. The [Walsh height proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cb442870066d75981445d897c4f50bef74d9a091/research/weil-full-cube-height-walsh-rank-lower-bound.md) uses the same character orthogonality but counts monomial rank rather than translation multiplicity. The fair parity conjugacy transports the statement to Z₂; it does not make a given integer trajectory or actual prime-gap tape fair. An adaptive decision tree that chooses later queried positions based on earlier answers is not covered by the bound in terms of depth alone.
