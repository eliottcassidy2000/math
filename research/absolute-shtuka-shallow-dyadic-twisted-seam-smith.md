# Shallow dyadic carry: replace the vanishing shear by a triangular overlap map

This closes the shallow dyadic strip left open by [Weil's calculation](https://github.com/eliottcassidy2000/math/blob/5cbb85be852b7a4e05849b9163217c70cd574637/research/weil-absolute-shtuka-shallow-carry-smith-odd-and-upper-dyadic.md). The point is not to force the old shear to vanish: its nonzero residue raises X-adic degree, so it is invertible in the overlap and cannot lower any marked pivot. Together with the [large-cut dyadic result](https://github.com/eliottcassidy2000/math/blob/e5a98ce41813f331187922c7f8d50ab6436353ee/research/absolute-shtuka-dyadic-transition-full-carry-smith-law.md) this gives the same Smith law for every positive truncation and every prime.

Put R=Z_2, e=2^(i−1), m=e−1, N=e+δ with 1≤δ≤e−2. The shorter top ranges N≤e can be removed on the N-slot truncated-polynomial presentation: the top Eisenstein factor is 2 times a unit modulo X^N, so removing it subtracts one from every one of the N Smith exponents. For the remaining range use the marked fiber product S_i=B ×_D O. Here B=S_(i−1), O=R[θ] at the top cyclotomic factor, and D=B/2B=O/(θ^m). Write h_B=X^N and h_O=θ^N, and put E=O/(h_O). The elementary divisors in the overlap chart S_i/X^N S_i (with zero padding to rank m+e) are the Smith exponents of X^N on B increased by one, plus N−m copies of one and e−(N−m) zero slots.

## Proof

Let ℓ:O→B be the R-linear lift induced by the power basis 1,θ,…,θ^(e−1). The top equation is θ^e=−2U(θ) with U a unit. The lower equation is ((1+X)^e−1)/X=0 in B. Its binomial coefficients have exactly one internal valuation-one coefficient, at X^(e/2−1); this follows from v₂(binomial(2^r,k))=r−v₂(k), by expanding (1+X)^(2^r−1) mod 2. Hence X^(e−1) is divisible by 2 in B, and
[
 X^N/2\pmod 2 = X^{N-e/2},\qquad X^e/2\pmod 2 = X^{e/2}.
]
Consequently X^(2e) belongs to 8B, since the square of the latter residue vanishes in D.

Define L(o)=h_B ℓ(o/h_O) over Q₂. For each basis monomial o=θ^j, put r=2e−N+j, so 4 o/h_O=θ^r U^(−2). If r<e, its power-basis coefficients below r are even. Terms of degree at least r give zero to L(o) modulo 2B, because multiplication by X^N/4 on those terms uses X^(N+r) in 8B. The lower terms give an integral element whose residue belongs to (X^(N−e/2)) in D. Here j<δ, so this degree exceeds j. If r≥e, use θ^r U^(−2)=−2θ^(r−e)U^(−1). Then L(θ^j) is integral and its residue belongs to (X^(N−e/2+r−e))=(X^(j+e/2)). Thus in all cases L is integral and its residue on every monomial raises degree strictly. Also L(h_Ou)=h_Bℓ(u) vanishes modulo 2B.

The change of coordinates (b,o)→(b−L(o),o) takes the original fiber product modulo X^N to the pullback
[
  B/(2h_BB)\;\times_D\; E,
]
where the new map E→D is f(o)=o mod θ^m minus L(o) mod 2B. This description follows directly: on dividing a relation by (h_B,h_O), the residues must match, so the remaining relation with second coordinate zero is exactly 2h_B B. Conversely any pair in the displayed pullback can be lifted and unsheared.

The map f is onto, as its first m columns are unit triangular. Moreover, if f(o)=0, the coefficients of θ^j in the power-basis representative are even for j<m: columns with j≥m vanish and the first m are triangular. Since δ<m and 2θ^δ O=θ^N O, this implies 2o=0 in E. So ker(f) is killed by 2, of length N−m. The projection of the pullback onto B/(2h_BB) splits as an R-module: lift the monomial basis of B to E through f, and note that the lifted linear map annihilates 2h_BB⊂4B, since 4E=0. This proves the claimed multiset, including the sharp missing strip. To express it in the original N-slot presentation, remove or add zero padding only; both presentations give R[X]/(X^N,F_i). The original un-divided carry with X^(N+1) has one additional free constant.

This is an exact local gluing calculation. It gives no global arithmetic Frobenius or height inequality. Conceptually it differs from replacing a missing comparison by a larger passive bank: the off-diagonal comparison remains in the map, but changes only higher degrees. The related [offset-versus-raw-residue comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/f9d6f831e52a48cf2af704ef6dfb600fce21a81a/abstract-concepts/collatz-144-1440-offset-versus-raw-residue-test.md) is another instance of keeping the same marked residue and changing the read, not an implication for Collatz.
