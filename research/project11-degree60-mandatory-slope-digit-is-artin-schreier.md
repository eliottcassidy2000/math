# The mandatory slope defect is a named Artin–Schreier digit

The [frozen-slope obstruction](https://github.com/eliottcassidy2000/math/blob/be62fd69a56492e5ff8067d18913f41440182509/research/project11-degree60-frozen-slope-universal-mod25-obstruction.md) can be turned into a read of the *actual* slope defect, without reconstructing the slope. For any mod-25 repair of the fixed quartet over any unramified extension, the projection of the divided slope defect to the Frobenius p-primary block is exactly y+c, c∈F₅, in the original coordinate. One coefficient reads the mandatory digit: its y coefficient is 1, independent of the repaired coordinates or of the extension degree. This is not an assertion that the proposed Lean pivot makes the projection available.

## Eliminate the two actual repaired coordinates

Write S=σ³, i=[2], and let λ be the common slope with residue 1/x. Subtract from the first coordinate the fixed cubic translation at the chosen phase; it is fixed by S and does not change λ. The resulting U has residue x. Write V for the second coordinate. Set W=λU, with residue 1. Define d by

    Sλ/(iλ) = 1 + 5d mod 25.

The left side has residue 1. With E_n=T^n−1, A_n=E_n/(T−1), k_n=i^(−n), B_n=k_n T^n−1, the three phase equations at n=6,7,9 are

    E_n(S)V = B_n(S)W − 5 k_n A_n(S)d mod 25.

Indeed S^nλ/(i^nλ) is the product of the n translates of 1+5d. The product of a first-digit error with S^n W uses only its residue 1. This derivation makes no restriction on the corrections to U or V.

Eliminate W as before. For n=7,9 the polynomials f,g of the frozen-slope note now satisfy f(S)V=5S^(−6) R_7(S)d, g(S)V=5S^(−6)R_9(S)d, where

    R_n = (k_n(k_6−1)T^n + k_6(1−k_n)T^6 + k_n−k_6)/(T−1).

Put D=(T−1)(T−i), a=f/D and b=g/D. In increasing coefficient order these quotients reduce mod 25 to

    a = (14,8,0,6,14,8), b = (14,16,2,19,0,8,2,19).

Take u,v by reducing b/(T−1), −a/(T−1) mod 5 (division after reduction) and then lifting their coefficients arbitrarily as integers; with the least nonnegative lifts,

    u=(1,0,3,4,4,1,4), v=(4,2,2,3,2).

Then ua+vb=5h mod 25, and h(1)=3 mod 5: a(1)=0 and b(1)=5 mod 25 and v(1)=3 mod 5. On the old residue of V, D(S)V=(1−2)·3=2. Thus h(S)D(S)V=1 mod 5. Substituting the right sides of the filtered equations gives the exact relation

    S^(−6) K(S)d = 1 mod 5,    K=uR_7+vR_9 mod 5.

The coefficient list of K is (1,3,1,2,2,4,3,3,1,2,2,4,2), so K=(T−1)L with L(1)=2 mod 5. This identity also proves the frozen-slope obstruction immediately since d=0 would make its left side zero.

## The tame projection and one marked coefficient

Write the order of S on the ambient residue field as 5^r m with m prime to 5. Project onto the fixed space of S^(5^r) by averaging the m powers of S^(5^r); call the projection P. It commutes with S and fixes y. On its image S−1 is nilpotent, hence L(S) invertible, with L(S) acting by L(1)=2 on constants. Apply P to the identity to conclude

    (S−1)P d = 3 = (S−1)y.

The kernel of S−1 within that projected field is F₅: S=σ³ and the projected field has 5-power degree. So P d=y+c as asserted. For a verified chart one may project first and then take any F₅-linear reader with values 0 on 1 and 1 on y. This is one scalar of a linear operation on the divided defect, not a claim that a single raw phase read can return it. Because P d already lies in F_(5^5), any marked linear retraction from the wild field to that base reproduces it without needing multiplicativity. Compare [the supplied additive clock's trace-one retractions](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4ede29a2fe169a9ebfe947926a8b75624737361c/notes/project11-one-clock-canonical-weighted-trace-retractions.md); forming the ratio still comes *before* the read. The result is a first-digit constraint, not the entire nonlinear slope comparison.

Archive parallels: [tensor Pascal carry](https://github.com/eliottcassidy2000/math/commit/6513270b78434e35114383d277b9f079576606ed) steers attention to the first divided digit; [ramified Pisano seam](https://github.com/eliottcassidy2000/math/commit/e006bb6c57f4ff2f3e251c8cdc893a48785910a0) motivates separating a tame mark from a wild correction; [polygonal and Golay sextets](https://github.com/eliottcassidy2000/math/commit/71a0ea052f72efbf6a997c15aa1aabfb1f3bbaeb) distinguish a structural label from the same numeral appearing in another read.
