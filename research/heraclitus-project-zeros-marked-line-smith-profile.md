# Left-inverse transport and the exact marked-line defect profiles

## Original source edge
In [Project Zeros P.M50779, lines 94–108](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L94-L108), `w104988` transports the image of a rational subobject S when the matrix t has an **integral** left inverse s. The proof writes the image as the joint constraint “s(y) lies in S” and “(I−ts)y=0,” using `w677185` for that reconstruction. Then `w373948` transports both pullbacks, and `w422231` handles zero. The [pinned reading edition, lines 100–114](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L100-L114) calls these `lift_map_of_left_inverse`, `map_eq_inf_comap_of_leftInverse`, `frobeniusLift_comap`, and `lift_bot`. These lines match current main (blob bdd8af0d2cb4cb37cfc8ddb9cabc6decba4bb890). This is a source comparison, not a new Lean compilation or an identification of the announced global definition.

## Ordinary-lattice theorem
Let T:Z^r→Z^m be injective, and fix a prime p. Let e₁≤⋯≤eᵣ be the p-valuations of the Smith factors of T. A primitive source vector v has line defect dₚ(v)=vₚ(content(Tv)), the number of powers missing from its image before saturation. For an **ordered integral basis**, a marked list f₁,…,fᵣ of line defects is realizable at p exactly when its sorted list h₁≤⋯≤hᵣ satisfies
```
e₁ ≤ hᵢ ≤ eᵢ    for every i.
```
Moreover independently chosen allowed lists at any finite set of primes are realized by one integral basis simultaneously. Primes away from all the nontrivial Smith factors always see a zero list.

Use Smith coordinates locally. For a vector v the defect is min_i(eᵢ+vₚ(vᵢ)). Thus every defect is ≥e₁. For any threshold q, a column with defect ≥q vanishes mod p in every row with eᵢ<q. Since basis columns are independent mod p, the number of marked defects ≥q cannot exceed the number of capacities eᵢ≥q. This Ferrers counting condition is exactly the sorted coordinatewise upper bound.

For sufficiency match the sorted marks to the sorted capacities. Keep column 1 equal to E₁. For i>1 use Eᵢ if hᵢ=eᵢ, otherwise use Eᵢ+p^(hᵢ−e₁)E₁. This is a triangular unimodular basis and realizes the marks by the minimum formula. Recover the required labels by permuting columns and, if necessary, changing one column sign for determinant 1. Transform back from local Smith coordinates and adjust a column by a p-adic unit to determinant 1, if needed. These are local matrices in SL_r(Z_p); each profile is determined modulo p^(eᵣ+1). For r≥2, SL_r(Z) surjects onto the product of the SL_r(Z/p^(eᵣ+1)) at the marked primes: over each local quotient row elimination generates by elementary matrices, and their coefficients lift via CRT with zero entries at the other primes. The r=1 claim needs no change of basis.

## Consequences and sharp examples
- With Smith valuations (0,e), each marked line separately can have defect e, but in a basis those two maxima cannot coexist. The exact profiles are (0,j) and (j,0), 0≤j≤e. This is a genuine shared-basis constraint, not a separate lifting cap.
- For T=diag(1,72), pick requested profiles (3,0) at 2 and (0,2) at 3. The matrix with columns (8,3) and (45,17) has determinant 1. Its image contents are gcd(8,216)=8 and gcd(45,1224)=9: the line receiving the whole available defect flips between the two primes in a single integral basis.
- The total marked line defect can be any integer from r e₁ to Σeᵢ at a given prime, since the capacity intervals fill every intermediate sum. The missing budget Σeᵢ−Σfᵢ is an actual finite index: the sum of separately saturated image lines lies in the saturation of the full image and the quotient has precisely that p-length. This proves the ordinary correction when rank-one reads forget their joint lattice.

This is the line-index counterpart of the earlier [simultaneous pullback denominator](heraclitus-project-zeros-split-pullback-denominator-budget.md). It does not assert the corresponding Smith spectrum globally for the numerical rank model, and supplies no Frobenius or geometric descent.
