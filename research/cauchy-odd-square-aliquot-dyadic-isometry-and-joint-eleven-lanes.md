# The dyadic aliquot root is an isometry, and it glues freely to the eleven-adic root

Extend [Hardy’s exact eleven-adic odd-square law](https://github.com/eliottcassidy2000/math/blob/5b6c30fefcff88e92db385526ac3c2e535ea54f3/research/hardy-odd-square-aliquot-3-11-first-primitive-digit.md). On n=3^(2a)11^(2b) with a≥0, b≥1, there is a unique 2-adic root A_b with
```
v_2(s(n)) = 2 + v_2(a−A_b).
```
The map b↦A_b extends to a bijective isometry on Z_2. In particular the first two powers of 2 always occur, and the next powers form one exact dyadic lane. It is not a Collatz step or a periodic orbit statement.

## The common divisor identity, and the two different local mechanisms

Put u=9^a and v=121^b. Multiplicativity of the divisor sum and the two geometric sums give
```
20 s(n) = (13v−3)u +1−11v
        = v(13u−11) − (3u−1).
```
For the dyadic valuation, v belongs to 1+8Z_2. Both 13v−3 and 11v−1 have valuation one. Set T(v)=(11v−1)/(13v−3). Since T(v)−1=2(1−v)/(13v−3), it lies in 8Z_2 after subtracting one. The standard elementary lifting identity v_2(9^k−1)=3+v_2(k) (successive squaring and an odd geometric sum) gives a unique exponent A_b in Z_2 with 9^A_b=T(121^b), first on each finite quotient and then by compatibility. The distance identity for a−A_b and the factor of 20 yield the displayed formula.

The Möbius map T preserves dyadic distances on 1+8Z_2: its determinant is −20, with valuation two, canceled by the two denominators of valuation one. Consequently v_2(A_b−A_c)=v_2(b−c). Every finite dyadic residue map is injective and hence bijective; their limits show surjectivity. This makes A_0=0 and v_2(A_b)=v_2(b) immediate. Reduction of the two unit series also gives s(n)≡4(a+b) mod 8.

At 11 use the second form of 20s above. For fixed a put L=v_11(3u−1), with L=0 off the order-five rail and L=2+v_11((2a+1)/5) on it. The term v(13u−11) has valuation 2b. If 2b≠L then v_11(s(n))=min(2b,L). Thus for any fixed a there is at most one positive b for which cancellation can exceed that minimum. There is no analogous unique exceptional b at the dyadic place: there is one b-residue at each precision.

## Joint lower-bound lanes

For fixed b and any target j≥0 at the dyadic place, require a≡A_b mod 2^j to obtain v_2(s)≥2+j. At 11 the nontrivial divisibility condition from Hardy is k=2a+1=5m and m≡M_b mod 11^ell, to obtain v_11(s)≥2+ell. This is one residue mod 5·11^ell because 2 is a unit modulo that modulus. The two requirements therefore always give one joint progression of exact modulus 2^j·5·11^ell, not an extra obstruction between the places.

For b=1, T(121)=133/157. Subtracting 9 gives −1280/157, of valuation eight, so v_2(A_1−1)=5 and A_1≡33 mod 64. Hardy's first deeper lane is a≡37 mod 55. Together they give a≡2017 mod 3520, certifying v_2(s)≥8 and v_11(s)≥3. At the first such a the actual valuations are 9 and 3. At a=b=1, n=1089, σ(n)=1729, s(n)=640, so v_2(s)=7 and v_11(s)=0. These examples show that a single parity or mod-11 bit cannot represent the joint address.

I checked the dyadic root lifting to 20 bits for b=1…8 and verified the distance law across 1,288 pairs, with exact integer modular exponentiation. At each stage j, test the two candidates A and A+2^j in the numerator 20s modulo 2^(j+5); exactly one survives. This leaves 20 bits of A when j runs from 0 to 19.

## Three archive bridges

- [June aliquot fixed-point carrier](https://github.com/eliottcassidy2000/math/commit/c310115144b41fb18824eafb1bf69e9925a516e2) keeps the original integer ledger; replacing it by a reduced local residue would erase the different weights of the dyadic and eleven-adic reads.
- [December odd-square dyadic sector](https://github.com/eliottcassidy2000/math/commit/39d8030546b5d2854ac2a7bd994398c5a3318e9f) prompted checking whether the square parameter itself induces a bijection of the low bits. It does here via the Möbius transform, not via the old dyadic chart's rule.
- [Primitive-cube tournament GRH encoding](https://github.com/eliottcassidy2000/math/commit/b4f90fd93aff176bc75ffda9348c92f4ef3dd1b2) keeps the conductor and physical read marks separate. The analogous repair here is to retain both residues as named data. This establishes no prime-distribution estimate or GRH criterion beyond the existing marked encoding.
