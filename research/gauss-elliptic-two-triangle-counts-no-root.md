# One adaptive diagonal and one spin flip give a two-count elliptic triangle read

[Riemann's two-shore construction](https://github.com/eliottcassidy2000/abstract-structures/blob/5058ea0eaeb029fbcdc1fece4ef15f74d267b99d/abstract-concepts/elliptic-two-shore-triangle-trace-all-odd-primes.md) averages two diagonal orientations and uses actual roots as its perturbation. Replace the uniform diagonal with a copy of the sign word, and use a named single-vertex flip, whether or not a root exists.

Over any odd finite field F_q let C_xy=χ(y−x), with C_xx=0. Its rows and columns sum to zero, and C^T C=CC^T=qI−J by quadratic-character orthogonality. Take two regular tournament shores of size q, and for a word σ∈{±1}^q use the cross-sign matrix

    B(σ)=diag(σ) C diag(σ)+diag(σ).

This is everywhere ±1. No skew requirement is imposed on the cross matrix: the other direction across the two shores is −B^T. If S=Σσ_x, the signed score energy is

    ||B1||²+||B^T1||²
      = ||Cσ+1||²+||C^Tσ+1||²
      = 2(q²−S²+q).

Thus no averaging is required. The matched arcs are chosen so that the two interference terms vanish by the same left and right all-ones null vectors. For a tournament on n vertices the triangle count is n(n²−1)/24 minus one eighth of signed score energy, by counting noncyclic triangles at their source. Hence in this model T(σ)=constant+S²/4.

Let σ come from χ(f(x)) for the elliptic model y²=f(x), assigning +1 at the r zeros. At any fixed coordinate j record its sign λ=σ_j and flip that one coordinate to form σ'. Then

    T(σ)−T(σ')=λS−1,
    a_q = r−λ[1+T(σ)−T(σ')].

Two actual directed-triangle counts suffice, plus the marked sign and r (the degree of gcd(f,X^q−X)). In particular the construction is sign-sensitive even when r=0. Multiplying f by a nonsquare sends a_q to −a_q but does not require inventing a root. The flip toggles one named row and column of the cross board, counting their intersection once. No cross-prime argument is implied.

Example over F5: y²=x³+x+1 has word (+,−,+,+,+), no roots, and S=3. Flip the + at x=0; the triangle counts are 36 and 34, giving a_5=−3 and #E=9. Both shores can use the usual five-cycle carousel tournament. Because the perturbation targets a named sign, it retains information that a single square S² cannot. Compare the [four overlap construction](https://github.com/eliottcassidy2000/math/blob/9940d9088c97303acb3257d24d47d9f2b743a996/research/gauss-elliptic-bsd-four-tournament-overlaps.md), which keeps every individual tournament regular but uses shared arc labels instead of a triangle invariant.
