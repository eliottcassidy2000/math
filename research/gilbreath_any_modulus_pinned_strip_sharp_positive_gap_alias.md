# Exact pinned-wall strip width for every modulus, with positive gap witnesses

[Euler's dyadic result](https://github.com/eliottcassidy2000/math/blob/3c3eb8e234a99e333c287c909e6d9cd8646590f2/research/gilbreath-dyadic-strip-sharp-width-and-first-overflow-bit.md) gave the lower bound for a general modulus and a dyadic sharpness example allowing a zero top gap. Here every modulus has an exact sharp width, even for strictly increasing integer tapes starting 2,3 with all subsequent labels odd and all wall entries already pinned to 1. The sharp witnesses differ in a deeper entry of the first ambiguous column, not in that column's top entry. They are not consecutive-prime tapes.

## Exact boundary and the one necessary mark

Number columns from zero at the wall in the gap triangle, after the initial difference of the input tape. If M divides 2, the first possible ambiguity is column 1. Otherwise put
```
B = lcm(4,M)/2 ;    j = 1+ceil(log₂ B).
```
The full mod-M chart recovers columns 0,…,j−1 exactly; at column j a cell is ambiguous precisely when its inverse parent data allow the two values A−B and A+B, with A≥B. The potential mask of such cells is computable from the recovered strip before reading the comparison bits. This is a guaranteed reconstruction statement: any candidate can still be ruled out by additional marked structure in a particular tape.

Indeed the inverse rule at a cell is A±C (minus only if A≥C). All nonwall entries are even and bounded by 2^column, obtained inductively from the known wall. At column one the choices are 0 and 2. At column ≥2, equality of two distinct candidate residues requires M|2C and C positive even; the least possible C is B. By minimality of j, 2^(j−1)<2B, so on column j only C=B can cause equality. For a family of moduli simply take their least common multiple. This also recovers the dyadic simultaneous-saturation constraint when B is a power of two.

## Positive sharpness using one extra top site

Take B=1,j=1 when M divides 2, and otherwise B,j as above. Put A=2^(j−1)≥B. Use the following two *gap lists*:
```
(1,2,4,…,2^j, 3A−B)  and  (1,2,4,…,2^j, 3A+B).
```
All gaps are positive; after the first gap they are even. Cumulative summation from 2 gives strictly increasing input tapes with the desired parity. The top gaps differ only in column j+1, by 2B, a multiple of M. After one difference, their common power-of-two prefix ends at A, and the final gaps are A−B and A+B. After the second difference those final gaps merge to B, and the entire remaining triangles coincide. The first difference in column j is therefore at row 1, between the predicted pair A±B. For B≤A even, fold the common final B against its left neighbors A/2,A/4,…,1: at each step the height stays between 0 and the previous driver, and all heights are even before the final driver 1. Hence the final entry is exactly 1. Earlier wall entries are already 1 from the power prefix. The exception j=1, B=1 has final entry 1 directly after the merger. Input residue agreement follows by summation, so the complete input and gap charts agree, not merely their recovered strips.

Example M=3: the positive gap tapes (1,2,4,8,16,18) and (1,2,4,8,16,30) have identical full ternary charts, wall ones, and column-four ambiguity 2 versus 14 at the next row. The ordinary top gap in column four is 16 in both. For the dyadic case this replaces the zero-gap witness without changing the first invisible column. A direct replay checks the formula for every M=1,…,1200 by recomputing both full triangles.

The [ternary joint pin atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/45f4efab7e21df0e959e0a4db9e267fc65db8c85/abstract-concepts/ternary-fold-joint-zero-pin-closure.md) keeps only flags; the present test uses full residues and a pinned known wall. The new pair does not preserve the decisive comparison sign, and the power prefix is already incompatible with actual primality once it passes 7. This gives the exact information boundary of the pinned strip, not a claim about the first unproved prime wall entry.
