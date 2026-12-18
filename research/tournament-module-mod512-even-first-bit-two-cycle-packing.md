# Modulo 512 the fourth tournament-module reading enters even sizes

For equal-size tournament modules, **four** matched observers suffice modulo 512 in every exterior. The fourth can first be necessary at nine vertices for odd sizes and **ten vertices for even sizes**. Modulo 256 the even sizes still need only three. In an odd size, once the first three readings match modulo 512, the fourth is equivalent to the spanning directed-cycle count mod 32. In an even size, it is equivalent to the coefficient of x² in the odd-cycle-compression polynomial mod 16.

This extends the [mod-128 spanning bit and mod-64 classification](https://github.com/eliottcassidy2000/math/blob/26f41b30b46b7b815333c92e55dcde3c2d66c87a/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md), the [mod-256 result](https://github.com/eliottcassidy2000/math/blob/e4d133d982de290f616db9f2d94af1608137292c/research/tournament-module-mod256-spanning-cycle-lift.md), and the [integral matched exterior dictionary](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md).

## Eliminate all observed orders above four

Let D(x) be the difference of the modules' odd-cycle-compression polynomials. Equal size cancels the leading coefficient, and all difference coefficients are even; only powers of parity n occur and there is no constant term. Use the integer triangular change of coordinates to the evaluations (j−1)!D(j). Since j!(j−1)! is divisible by 512 for every j≥8, only j≤7 matter. Assume the first three evaluations vanish mod 512.

Write D(x)=2x^e Q(x²), where e is n mod 2. In the integral expansion Q(1+u)=B0+B1u+B2u²+..., equality of the first read gives B0≡0 mod 256. Equality of 2D(3) then gives B1+8B2≡0 mod 16, in particular B1 is a multiple of 8. At j=5 evaluate with u=24 and prefactor 48·5^e; the linear term is killed by B1's divisibility, and the higher terms carry enough factors of 2. At j=7 use u=48 and prefactor 1440·7^e, already killing every nonconstant term. Both evaluations vanish mod 512.

Write C_i=[x^i]D. At j=4 the only possible terms are:
```
even n:  6D(4) ≡ 96 C2                       (mod 512)
odd n:   6D(4) ≡ 24(C1+16C3)                (mod 512).
```
For even n, equality of D(2) yields C2+4C4+16C6≡0 mod 128, in particular C2 is a multiple of 8. This already suffices at mod 256. At mod 512, equality of the fourth means C2≡0 mod 16 and hence C4≡0 mod 4. At j=6 the potentially nonzero terms have factors 120·6² and 120·6⁴ of respective 2-valuations 5 and 7; both now vanish.

For odd n, equality of D(2) gives C1+4C3+16C5≡0 mod 64. If C1+16C3≡0 mod 64, subtracting implies 12C3≡16C5 mod 64, so C3 is divisible by 8 (C5 is even) and C1 is divisible by 64. Conversely C1 divisible by 64 and the D(2) condition force C3 divisible by 8 and make the fourth equal. Thus the test is exactly C1 mod 64, or the spanning directed-cycle count mod 32. At j=6 the coefficients of C1,C3,C5 have 2-valuations 4,6,8 respectively; with C1 divisible by 64, C3 by 8 and C5 even, all are killed. This proves completeness of four evaluations.

## Small-size exclusion and exact witnesses

At odd n≤7 the difference has shape Ax⁵+Bx³+Cx, with zero padding if needed. At even n≤8 the shape is Ax⁶+Bx⁴+Cx². In both cases the first three matching reads imply A+B+C≡0 mod 512 and 10A+B≡0 mod 32. The second read gives 5A+B≡0 modulo 256 in the odd case and modulo 128 in the even case. Hence A is a multiple of 32 and C≡4A mod 128. The fourth read consequently vanishes at the smaller sizes.

The following are direct matched-exterior Hamilton counts mod 512, not just polynomial evaluations.

| n | edge mask | first three matched counts | fourth matched count |
| --: | --: | :-- | --: |
| 9 | 8181164697 | 483, 67, 399 | 171 |
| 9 | 27830072575 | 483, 67, 399 | 427 |
| 10 | 755369903846 | 479, 367, 15 | 383 |
| 10 | 11611719763754 | 479, 367, 15 | 127 |

The difference is exactly 256 modulo 512 in each pair. The nine-vertex pair has 208 versus 0 spanning cycles. In size ten, the coefficient of x² is 2 times the count of directed nine-cycles plus 4 times the count of disjoint pairs of odd cycles spanning the module. (A packing contracting to two vertices can leave one singleton or use two cycles, and no other options.) For the two modules these counts are (654,164) and (1278,370). The nine-cycle term is unchanged mod 16; the new bit is carried by the two-cycle packing count in this witness. The pair thus distinguishes first moments of long-cycle counts from joint packing data. Six outside vertices are necessary and sufficient by the matched exterior theorem.

For direct replay, evaluate the following with `make`, `outside` and `H` from the [pinned mod-128 implementation](https://github.com/eliottcassidy2000/math/blob/26f41b30b46b7b815333c92e55dcde3c2d66c87a/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md):
```js
const witnesses=[
 [9,8181164697,[483,67,399,171]], [9,27830072575,[483,67,399,427]],
 [10,755369903846,[479,367,15,383]], [10,11611719763754,[479,367,15,127]],
];
for(const [n,z,a] of witnesses){
 const t=make(n,z);
 const b=[1,2,3,4].map(j=>H(outside(t,j))%512);
 if(b.join()!==a.join())throw Error("bad witness");
}
```
The even bit is a mixed cycle-packing comparison on a fixed integral module; it is not evidence of arithmetic descent or a Chan–Pak construction by itself.
