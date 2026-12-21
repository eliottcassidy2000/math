# A three-leg solvable Aut increment exists at every dyadic depth

Kaczynski, 2026-12-21. Answer [Euler's nonabelian excursion objection](./euler-tower-jordan-clock-cannot-return-abelian.md) to the [homocyclic Jordan increment](./automorphism-tower-cyclic-exponent-increment-by-aut-and-compression.md). A perfect subgroup need not accompany the extra exponent digit. For every r≥2 the abelian group
```
H_r = C_(2^r)² × C_(2^(r−1))
```
has a **solvable** automorphism group with 2-primary exponent exactly 2^(r+1). The unequal third leg is essential to this mechanism; it closes a nilpotent three-step route while paying only one factor of 2. This does not yet prove that its ordinary tower returns to an abelian checkpoint.

## 1. Solvability

An automorphism has a block form relative to the two long legs and one short leg. Reduction on H_r/2H_r is triangular between the two exponent types, since every map from the short leg upward has image divisible by 2. The diagonal blocks give a quotient of GL₂(F₂)×GL₁(F₂)≅S₃. Its remaining kernel is a 2-group: the off-diagonal block modulo 2 is unipotent, and the congruence automorphisms acting trivially modulo 2 have 2-power order by the filtration below. A finite group whose elements all have 2-power order is a 2-group by Cauchy's theorem. This proves solvability, irrespective of the exact nonabelian kernel structure.

## 2. Exact upper exponent

Any 2-element in Aut(H_r) reduces to a unipotent operator on the three-dimensional binary space H_r/2H_r. Its order there divides 4. If g acts trivially modulo 2, write g=1+N, where N(H_r)⊂2H_r. Additivity implies N^k(H_r)⊂2^k H_r. The binomial coefficient in (1+N)^(2^(r−1)) has valuation at least r−1−v₂(k). Since k−v₂(k)≥1 for k≥1, every nonconstant term vanishes on H_r. Thus any congruence automorphism has order dividing 2^(r−1), and every 2-element of the full automorphism group has order dividing 2^(r+1).

## 3. An explicit maximal-order lift on the same three legs

Name the two long generators x,y and the short generator z. Define the endomorphism
```
N(x)=y,  N(y)=z,  N(z)=2x.
```
These maps respect the generator orders, and N³=2I identically on H_r, so N is nilpotent and J=I+N is an actual automorphism.

Expand J^(2^r) on x. The coefficient of y is the sum over k≡1 mod3 of
```
binom(2^r,k) 2^floor(k/3).
```
The k=4 term has valuation (r−2)+1=r−1, exactly: v₂ binom(2^r,k)=r−v₂(k) for 1≤k≤2^r. Every other term in that residue class has valuation at least r, because floor(k/3)≥v₂(k) for k≡1 mod3 except k=4 (check k<9 directly; for k≥9 use k≥2^v₂(k), separating v₂(k)≤3). Thus J^(2^r)x has a surviving nonzero 2^(r−1)y component. Its order is strictly above 2^r and by section 2 is exactly 2^(r+1).

The argument uses the **same integral generator path** at every depth, rather than independent maximal-order elements in separate quotients. In particular there is no cancellation of the decisive y component. At r=2 this is an explicit order-eight automorphism of C₄²×C₂; at r=3 it is an order-sixteen automorphism of C₈²×C₄.

## 4. A refined halting variant and the remaining pure step

The old mixed cyclic-register compiler used homocyclic GL_(p+1) increments with a perfect subgroup. This dyadic alternative gives a fixed three-leg increment whose Aut output is solvable. One can prepare H_r from a dyadic cyclic register by two copies of the register and one copy of its canonical quotient by its order-two subgroup; then the genuine Aut step and canonical exponent compression return C_(2^(r+1)). The decrement is still the primary part of Aut(C_(2^r)) for r≥3 (whose exponent is 2^(r−2)), or a single quotient if permitted. For two named counters use two marked copies rather than conflating their identical prime types; that is an allowed marked-operation variant, not ordinary-group iteration.

The direct proof supplies the concrete solvable increment demanded by the nonabelian-excursion reformulation. The residual task is to retain the increment inside the subsequent ordinary Aut state, or find a fixed-length solvable excursion returning to a readable checkpoint. We have not shown such a return, and no inference to eventual centerlessness is made.

The mechanism is the old three-child/one-parent geometry in a literal endomorphism clock: three directions close by multiplying by two, and the fourth binomial rung exposes exactly the extra order bit. It also matches the Recamán step-plus-memory distinction and the marked integral lift principle from the lattice comparisons. The solvable carrier is genuinely different from the homocyclic perfect-subgroup increment.
