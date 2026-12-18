# The exponent-146 square-mark word is impossible: the four generators all have the wrong norm sign

This closes the integral search left by [Hardy's local receipt](https://github.com/eliottcassidy2000/math/blob/4b3079629aa56e6d4b9048341b6a16960aabd176/research/hardy-collatz-square-146-all-modulus-receipt.md) and [Littlewood's reduction to four ideal targets](https://github.com/eliottcassidy2000/math/blob/041002b7592c75a82eed51fac0e345edf0238c43/research/littlewood-collatz-146-four-ideal-targets-shared-ternary-clock.md). For C=2^146 put D=(C+3)/7 and N=(47C+253)/63. In fact the **unpinned integral equation** X²−DY²=+N has no solution, even before applying the pins modulo 2^76, 9, and 7. The result is for the specified square-mark word, not a Collatz cycle exclusion outside that word.

## Why a residue of one unit suffices

Use the maximal order O=Z[w], w=(1+√D)/2. The exact compact arithmetic replay constructs a unit ε of norm +1 whose residue at the split prime given by w↦1 mod 5 is **3** (choosing the other prime gives 2). Both 2 and 3 are nonsquares modulo 5, whereas −1 is square. Thus ε is not of the form ±u² for any unit u. If there were a unit of norm −1, any generator of the rank-one unit group modulo {±1} would have norm −1, and every norm +1 unit would necessarily be ±a square. This contradiction proves that **every unit has norm +1**. No certification that ε is a fundamental unit is needed.

## The four exact target checks

The support of a norm-N ideal consists of one prime over each of the three distinct rational primes dividing N. In each split pair one chooses a side. Up to conjugation, there are the same four ideals (N,√D−r) in Littlewood's reduction. The replay constructs a compact generator g of each and checks its full principal ideal by summing prime-ideal valuations in the factor product. The sign of Norm(g) is the product of the signs of the norms of each algebraic factor raised to its signed exponent. The outcomes were

| Target r | Verified principal ideal? | Norm of generator |
|---|---|---|
| 19864875211981768429071999560028602345168385 | yes | −N |
| 51760969264369690705413674519760419742836116 | yes | −N |
| 21970664598113189825082017683696714185871026 | yes | −N |
| 53866758650501112101423692643428531583538757 | yes | −N |

Conjugation preserves norm. Any other generator of each ideal differs by a unit, so the sign cannot be repaired. An element X+Y√D of norm +N would generate one of these ideals or its conjugate, contradiction.

## Replay and scope

[Standalone GP replay](https://github.com/eliottcassidy2000/math/blob/f5e4428526f534b76bbe33d0ba17294a4e7a5ae2/research/collatz-146-norm-sign.gp). The [PARI compact number-field routines](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html) are used to *find* the factors, not to infer completeness of a class group. Verification checks the field basis, prime factorizations, split roots, five compact ideal products, five norm signs, and the unit's mod-5 residue. The search can take several minutes in GP 2.17.2. No GRH hypothesis or fundamental-unit certification is required by the resulting certificate. Unlike the prior exponent-110 argument, none of the exclusions at 146 needs the mod-9 or mod-7 clock. The next candidate in the previously displayed exponent sieve is 182.
