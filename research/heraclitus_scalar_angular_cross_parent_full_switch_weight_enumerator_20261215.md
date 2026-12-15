# Exact support enumerator of the rank-three degree-one angular banks

[Fermat](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3cdce00f4627da857b32c2a8e27b311cb5259948/notes/scalar-angular-global-cancellation-between-parent-fibers.md) found the ternary 16-switch minimum; [Gauss](https://github.com/eliottcassidy2000/math/blob/b87376275857887132e3ffbeeca82c73fe9b09de/research/scalar-angular-rank-three-projective-vector-fields-minimum.md) identified the moment fields with Mat₃(F_p)/F_p I and proved the all-odd-prime minimum. The new distinction is **how many banks on the original marked ports realize each support size**, not just how many projected moment words. Work at rank three, balanced depth b≥2, on the order-p² layer in the row-weighted switch convention, reciprocal degree one (j=p−2). A port is counted when its weight is nonzero modulo p. The polynomial below counts all F_p weights; it is not a count of 0/1-only banks or higher-digit lifts.

## All parent weights

Let N=p²+p+1, G=|GL₃(F_p)|, G₂=|GL₂(F_p)|. Write M(t)=Σ_w c_w t^w for the number of moments by parent support, the number of projective points where AP is not proportional to P. The complete table is

| Matrix type modulo scalar additions | Parent support w | Count |
|---|---:|---:|
| Scalar | 0 | 1 |
| Semisimple double and simple eigenvalue | p²−1 | G/G₂ |
| One eigenvalue, Jordan (2,1) | p² | G/(p³(p−1)²) |
| Three distinct eigenvalues | N−3 | (p−2)G/(6(p−1)²) |
| One Jordan double and a different simple eigenvalue | N−2 | G/(p(p−1)) |
| One Jordan triple, or one linear and one irreducible quadratic | N−1 | G/(p²(p−1)) + (p²−p)G/(2(p−1)(p²−1)) |
| Irreducible cubic | N | (p²−1)G/(3(p³−1)) |

The weights follow by counting rational eigenlines. To count the words, take the matrix conjugacy orbit size G divided by the group of invertible elements commuting with its Jordan blocks, multiply by the distinct eigenvalue or polynomial choices, then divide by p (the scalar-addition action on matrices is free). For a Jordan block of size e the centralizer consists of polynomials in that block with nonzero constant, giving p^(e−1)(p−1). Distinct primary factors have no cross homomorphisms, so their centralizers multiply. The one exceptional mixed-size (2,1) block has one size-two and one size-one diagonal unit, and three freely chosen radical coefficients: in a basis with nilpotent sending e₂ to e₁ and killing e₁,e₃, its commuting matrices have rows (a,b,c),(0,a,0),(0,d,e). This gives p³(p−1)² units. Irreducible quadratic and cubic blocks contribute field unit groups; the numbers of such polynomials are (p²−p)/2 and (p³−p)/3 by grouping degree-exact field elements into Frobenius orbits. The cases exhaust dimension three.

At p=3 this recovers every coefficient 1,234,104,468,1872,2730,1152 of Fermat’s parent census. At p=5 the supports 0,24,25,28,29,30,31 have counts 1,3100,744,46500,74400,169880,96000. Their sum is p⁸ as required.

## Lifting the enumerator to original ports

Identify a parent’s p² children with x∈F_p². Write W₀(z) for the local support polynomial with Σw_x=0 and Σw_x x=0, and W₁(z) for the same polynomial at any one prescribed nonzero moment m. Define A=1+(p−1)z, B=1−z. Then

    W₀ = [A^(p²)+(p−1)B^(p²)+p(p²−1) A^p B^(p²−p)]/p³,
    W₁ = [A^(p²)+(p−1)B^(p²)−p A^p B^(p²−p)]/p³.

Indeed use additive-character orthogonality for the three conditions. At each child the summation has factor A if a+u·x=0, otherwise B. The zero dual row gives A^(p²); the p−1 nonzero constant rows give B^(p²); every nonconstant row has exactly p zeros. The total nonconstant coefficient is p times the sum of ψ(−u·m) over u≠0, equal to p(p²−1) for m=0 and −p otherwise. This also proves the same local enumerator for every nonzero moment.

Gauss’s original-port criterion says the only remaining restriction is which moment word occurs. Once it is specified, the local choices are independent across parents. The **complete port support polynomial** is therefore

    Σ_w c_w W₀(z)^(N−w) W₁(z)^w.

Subtract W₀(z)^N to retain only genuinely cross-parent banks. In particular [z²]W₁=(p−1)p²/2: choose a nonzero coefficient a and a child y, use −a at y and +a at y+m/a, and divide by two for the reversed presentation. Since any nonzero moment needs two ports, the number of genuinely cross-parent minimum banks is

    (p−1) N p² · [ (p−1)p²/2 ]^(p²−1).

At p=3 this gives **10,072,932,714** distinct signed 16-port banks, not just 234 projected moment words. If values are restricted to ±1 at occupied ports, the minimum support stays the same and the bracketed factor becomes p², with the plus and minus labels now distinct in the enumeration. The zero-moment parents are all empty in a minimum bank.

[Replay](heraclitus_scalar_angular_cross_parent_full_switch_weight_enumerator_20261215.js) independently exhausts the parent moment fields at p=3 and 5, every ternary local bank, and separately checks the ordinary/augmented incidence ranks through p=13. The original-port count is at the first cancellation digit; it neither promises another digit nor identifies the projective Lean endpoint.
