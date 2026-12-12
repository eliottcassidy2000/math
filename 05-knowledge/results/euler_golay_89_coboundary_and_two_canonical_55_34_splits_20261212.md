# The two canonical 55|34 splits of the Golay 89-cell disagree at 44 supports

Use [the Golay syndrome presentation](https://github.com/eliottcassidy2000/math/commit/5a592d43818132ba1ba9b0f6470f868dd594ac76), with α a root of X^11+X^9+X^7+X^6+X^5+X+1 and α of order 23. Write c(x) for the decoded support centroid, and let D=F_(2^11)^×/<α>≅C_89. Every coset has one representative s(d) of decoded centroid zero, because multiplying by α translates support. This explains the user's multiplication table on 89 cells.

**Separate the multiplicative center from the decoded center.** Define
  m(x) = 15 log_α(x^89) mod 23,
since 15·89≡1 mod23. Then m is a homomorphism, m(α)=1, and the actual multiplicative complement is ker m. Let f(d)=m(s(d)). Multiplication in the decoded section has exact centroid carry
  c(s(d)s(e)) = f(d)+f(e)−f(d+e).
Indeed removing that decoded centroid gives s(d+e); apply m to both sides. Thus the carry is a coboundary, removed by shifting s(d) by α^(−f(d)). Frobenius gives f(2d)=2f(d), because both c and m scale by two and the centroid-zero section is stable under squaring. At the identity f=0; the other 88 phase positions split into eight length-eleven orbits, so the entire mismatch is determined by eight marked charges. This is an exact finite example where changing the section can kill a carry but cannot keep the original meaning of its mark.

The following are representatives of the eight nontrivial phase orbits in the decoded zero cell, with charge f and type; computation is by raising the stated syndrome to 89 and comparing with α powers.

| Support | Charge mod23 | Type |
|--|--:|--|
| 0,1,22 | 10 | transitive |
| 1,2,20 | 6 | directed triangle |
| 1,3,19 | 8 | transitive |
| 1,4,18 | 5 | transitive |
| 1,5,17 | 11 | transitive |
| 1,7,15 | 22 | directed triangle |
| 1,22 | 10 | pair |
| 5,7,11 | 1 | transitive |

Each orbit really has size 11, since these representatives are not the identity and doubling has order 11 on D. The listed orbits are distinct by squaring as polynomials modulo the stated irreducible, and account for all 89 supports with the singleton. One can replay each row by summing α^i over its support and applying m; squaring the syndrome both doubles its support and doubles its charge. In particular every nontrivial charge is nonzero, so **the decoded-zero fiber and actual multiplicative complement meet only at 1**.

Exactly five orbits have nonsquare charge and three square charge. Thus charge gives a second canonical cut: 55 nonsquare-charge supports, and 34 square-or-zero-charge supports. This is not [the transitive-vs-other 55|34 cut](https://github.com/eliottcassidy2000/math/commit/0b54b0b4daf2771bf672c0ae473e8ea2b4fb80f1). Their overlap matrix (rows transitive/other and columns nonsquare/other) is
```
33 22
22 12
```
so they disagree at 44 supports. Equal cut sizes do not make the two phase rules interchangeable.

Finally, the user’s centered pairs {±2} and {±4} multiply to the syndrome with decoded support {7,9,19}, by direct polynomial multiplication. Its centroid is 4 and subtracting it gives **{3,5,15}**. Equivalently the two input charges are 20 and17, the centered output charge is 10, and (20+17−10) mod23 is 4. This gives an exact occurrence of the older {3,5,15} address in the current product, not a claim about its use in the Moore or Chan–Pak proofs.
