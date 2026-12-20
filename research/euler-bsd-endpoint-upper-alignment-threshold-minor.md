# One named minor decides upper endpoint visibility at a given precision

[The endpoint interval calculation](https://github.com/eliottcassidy2000/math/blob/c0e8ecf32b956abddc98c78537850f3d301df3d3/research/gauss-bsd-ordinary-endpoint-fixed-smith-residual-interval.md) gives the best and worst observable length given only two separate Smith types. The upper end has an exact first-residue test on the *actual* alignment matrix, not only examples attaining it.

In Smith bases write the composite as diag(q^e) U diag(q^α), with both exponent lists increasing, and U invertible over the DVR. At integer precision D put

    r₋ = #{i: e_i+α_i<D},     r₊ = #{i: e_i+α_i≤D}.

The upper bound Σ_i(D−e_i−α_i)_+ is attained if and only if for some r between r₋ and r₊ the residue matrix U mod q has an invertible r×r submatrix whose row indices achieve the r least e-exponents and whose column indices achieve the r least α-exponents. Interpret r=0 as an automatic pass. Ties allow any minimum-weight index sets, not only the first r indices in an arbitrarily chosen Smith basis.

**Proof.** For row set I and column set J the exact valuation is Σ_I e+Σ_J α+v_q(det U_(I,J)). There is no sum over other index sets in this expression after adopting these Smith bases. Thus the r-th determinantal valuation is at least B_r=Σ_(i≤r)(e_i+α_i), with equality exactly for a minimum-weight unit minor as specified. The observable length is max_r(rD−s_r), with s_r the actual determinantal valuation and s_0=0. The maximizing ranks for the bound with B_r are exactly the interval [r₋,r₊]. To attain that bound one of those ranks must have s_r=B_r. This proves both directions. If the test fails, the upper bound misses by at least one digit.

There is a rank-only way to make each of these tests, incorporating ties. Let R₀ be the compulsory row indices (exponents strictly below e_r) and R₁ the allowed row indices (exponents ≤e_r). Define C₀,C₁ similarly for columns. Use the submatrix V=U mod q on R₁×C₁. A qualifying unit minor exists iff:
1. rank V≥r;
2. the compulsory rows are independent on C₁ and the compulsory columns are independent on R₁;
3. |R₀|+|C₀|−rank V[R₀,C₀]≤r.

To prove sufficiency, choose r rows containing R₀, independent as rows of V and making the compulsory columns independent on those rows. Starting with R₀, extend the restrictions to C₀ to full rank using exactly |C₀|−rank V[R₀,C₀] additional rows. Each added row is independent in V because its restriction is independent. By condition 3 this still uses at most r rows. Complete to r independent rows using condition 1. On the resulting r×|C₁| matrix the compulsory columns are independent, so extend them to an r-column basis. For necessity, an invertible r×r minor has independent compulsory rows and columns. Adding the r−|R₀| other rows raises the rank on C₀ by at most r−|R₀|, giving condition 3.

For the reported four-jet example α=(1,4,5,6), e=(0,0,2,3) at D=6, only rank 2 maximizes the upper bound. Thus seven digits are observable exactly when the top-left 2×2 block of the marked U is nonsingular mod 5. Higher lifts of U cannot change this yes/no answer, though they can change the number below seven. This is a precise check on the named endpoint, not an identification of the endpoint supplied by the BSD manuscript.

Conceptually the compulsory/allowed rows and columns are nested Ferrers boundaries. Independent row and column budgets do not suffice: the intersection rank in condition 3 is the mixed comparison, in the same spirit as the earlier named tournament seam.
