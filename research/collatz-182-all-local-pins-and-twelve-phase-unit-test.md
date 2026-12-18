# The 182 square-mark equation passes every local pin; its generator test has twelve phases

Continue the [two positive-sign ideal targets](./riemann-collatz-182-two-ideal-targets-positive-sign.md) and [20-million-convergent height floor](./riemann-collatz-182-exact-20335557-digit-height-floor.md). For C=2^182 put D=(C+3)/7 and N=(47C+253)/63. The required pins are X²−DY²=N, 2^94|X, 9|Y, Y²≡1 mod 7. The factorizations, local split conditions, and the ramified exclusion of norm −1 units are taken from the exact target note.

## Every local marking is soluble separately

At 2 the quotient −N/D is 1 mod 8 (D=5,N=3 mod 8). Take X=0 and a 2-adic square root Y. At 3 take Y=0, since N is a square unit (N=4 mod 27). At 7 take Y=1 since N+D=1 mod 7, and lift the square root for X. At every ramified odd prime N is a square unit by the certified input; again take Y=0. At either prime dividing N, impose the chosen orientation of either ideal by taking Y=1 and X in the required root class of D modulo that prime. Since N+D is a nonzero square modulo that prime, Hensel lifts X to solve X²=N+D, and the valuation of N forces exactly the prescribed orientation. At every remaining odd prime, if D is square, solve by factoring the split norm; if D is nonsquare, the norm from F_(p²)^× surjects onto F_p^×, and a nonzero derivative permits lifting. All local choices satisfy their marked congruences simultaneously within the given local field. Thus no finite congruence sieve in the original variables with these pins can exclude the 182 word.

## From any principal generator to a finite marked-orbit test

Suppose one oriented ideal is principal and choose a generator α. Its norm is +N automatically. Let η be a fundamental norm-one unit (all units here have positive norm), and consider αη^i up to overall sign. Check only the first **twelve** phases for:
1. integrality in the coefficient order Z₂[√D];
2. 9|Y;
3. Y²≡1 mod 7.

These three pins are preserved by η^12: modulo 2 in the maximal order the unit group has order three (D≡5 mod8), and taking the third power lands in the coefficient order. At 3 the prime splits, and the mod-9 norm-one group has order six, so η^12=1 there. At 7 it is inert, with norm-one group of order eight; η^12 is a scalar sign, which preserves Y². The twelve-phase bound does not require knowing the actual local orders. More explicitly at 7, starting from 1+√3 in the norm-5 fiber, multiplication by 2+√3 (of order eight) gives the Y²=1 phases 0,3,4,7. Thus the sign-quotiented test retains two of the four residues rather than requiring the entire unit modulo 7.

For each of the twelve surviving phases, write η^12=A+B√D in the coefficient order and b=v₂(B). Multiplying the unit by −1 if needed, assume A≡1 mod 4; this does not affect any pin. Norm one and D≡5 mod 8 imply B≡0 mod 4, so b≥2. Every integral-coefficient point of norm N≡3 mod8 has X≡0 mod4 and Y odd. Successive squaring of the unit gives v₂(B_(2^k))=b+k. Also A_(2^k)−1 has valuation 2(b+k)−1, by A_(2^k)^2−D B_(2^k)^2=1 and its sign normalization. Consequently shifting the exponent by 2^k changes the X coordinate at exactly bit b+k:
```
v₂((A_(2^k)−1)X + D B_(2^k)Y) = b+k.
```
By lifting the exponent one binary digit at a time, the X-coordinates cover exactly one additive coset modulo 2^b at every higher precision. The 2^94 pin is therefore possible in this phase iff the initial X is zero modulo 2^min(94,b), with one exponent class modulo 2^max(94−b,0). In particular, finding a generator and the required unit residues is still essential; separate successful local solutions are not a global generator.

The criterion is the 182 analogue of [the 146 dyadic shared-phase result](./collatz-146-shared-phase-exact-dyadic-pin-criterion.md), but the 7-group is now octal and its mark is a union of two classes modulo sign. Compare the [fixed-radius CRT pairing bit](./hardy-circle-chord-crt-pairing-bit-not-carry-parity.md) and [the rational associator’s local–global separation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/642189edd973bb7f10b6e0c0bb951bd6b7b16943/sources/project-zeros-associator-midpoint-repairs-and-invariant-subspaces.md): exact local witnesses do not identify a common global one. No assertion is made that either 182 ideal is principal.
