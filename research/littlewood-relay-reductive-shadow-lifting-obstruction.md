# When the relay's reductive shadow cannot lift back as a complement

The [block relay theorem](littlewood-relay-zero-cost-block-ldu-and-complete-order.md) gives G/O_p(G)=∏_C SL_(n_C)(F_p), with C the reciprocal zero-cost components. Its integral block formula does not mean that this quotient is a direct or semidirect product complement.

**A nonsplitting test.** Let p≥5. Suppose a component C has at least two slots and height h_C≥2. If every active round trip from it to any other component and back has cost at least two (D_CD+D_DC≥2 for all D with both directions active), the projection G→G/O_p(G) admits no section.

For proof, the diagonal C-block modulo p² is now a homomorphism G→GL_(n_C)(Z/p²). On multiplying two group elements all additional cross terms in that block involve a round trip and have valuation at least two; a missing direction means zero. Mod p this homomorphism reduces to the C-coordinate of the reductive shadow. A section of the full shadow, restricted to its single C-factor, would therefore lift every order-p elementary transvection of SL_(n_C)(F_p) to a matrix of order p in GL_(n_C)(Z/p²). This is impossible: write the lift as (I+pB)(I+E), with E one elementary matrix unit, E²=0. Its p-th power is
```
(I+p · Σ_(j=0)^(p−1) Ad(I+E)^j(B)) (I+E)^p = I+pE ≠ I.
```
Here the sum vanishes modulo p, since (I+E)^j B(I+E)^(-j) is a polynomial in j of degree at most two and p≥5. This applies regardless of the number or height of other components.

**A splitting test.** If every nontrivial component has height one, the internally generated field SL blocks, acting independently on their own slots, give an explicit section. Singleton components may still have any height.

Thus for networks where all active intercomponent round trips cost at least two, splitting is equivalent to every nontrivial component having height one (p≥5). Cost-one couplings are the exact gap left by this proof: an off-block excursion can reach the mod-p² pivot, so the diagonal lift used in the obstruction need not be a homomorphism. This distinction is about the generated relay group, not a claim about its first complete Aut rung.

## Large-p refinement: allow cost-one returns

Write m for the number of zero-cost components. If p>2m+1, the nonsplitting conclusion holds whenever any matrix component has height at least two, without a round-trip condition. Suppose a section lifts one elementary transvection of that component and is identity on the other reductive factors. Write its lift as I+X, using compatible integer representatives, and write X=X₀+pX₁. Choose X₀ with only the strict entries of the zero-cost component DAG and the single within-component elementary matrix E. Its block diagonals are zero except E, with E²=0. Thus X₀^(m+1)=0 already integrally: a nonzero product can spend at most m−1 strict block steps and one internal E step. A term of X^p with zero or one occurrence of pX₁ therefore vanishes, because with one occurrence its p−1 other factors form two consecutive X₀ segments, each of length at most m. Terms with two or more occurrences are zero modulo p². So X^p≡0 modulo p². In the C diagonal block, X^j mod p is E^j (a zero-cost walk never leaves and returns); in the binomial expansion of (I+X)^p its only nonzero contribution modulo p² is pE. It is nonzero on the height-at-least-two slots, contradicting the order of the required lift. Compatible integer multiplication gives the correct powers after each output row is reduced, even for height-one slots.

In particular, when p>2m+1 splitting is equivalent to all nonsingleton components having height one. The remaining possible exceptions now require both a small prime relative to the number of components and a cost-one return.
