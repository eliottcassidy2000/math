# A fixed positive prefix ratio with no eighth-power wheel exceptions

The [two fixed-prefix character tests](gilbreath-wheel-character-test-exact-chebotarev-pass-density.md) have rare exceptions. A different fixed ratio eliminates all of them: **C/K=424/295 gives full-arm minimum (p−1)/8−1 at every eighth-power transversal prime p>19764.** The physical prefix itself can be fixed before choosing p, and all proper subfamilies pass all wheels. No quotient-log or auxiliary-field test is needed.

## Force a class collision rather than test for one

For the width-eight alternating/full prefix, center at the end of the full block. Its old full tile consists of the eight negative multiples of F=C+5K. Outside that tile, the farthest and nearest prefix offsets have magnitudes 16C+44K and 9C+40K. Choose their ratio to be 81/64:
```
(16·424+44·295)/(9·424+40·295) = 19764/15616 = 81/64.
```
On an eighth-power transversal prime, let a,b be the symbol exponents of 2 and 3. Necessarily a=2 or 6 and b is odd. Thus 81/64=3⁴/2⁶ has symbol exponent 4b−6a=0 mod 8. The two distinguished offsets are distinct but in the same character class. So the eight extra prefix positions cannot place one point in each class. A cover with n−2 full arms, n=(p−1)/8, would need exactly that distribution, since every full arm meets each class exactly once, and 8(n−2) is precisely the hole count. This rules it out uniformly. The disjoint tiling in the coset of the old full tile supplies n−1 arms (choose that tile for deletion). Any other tile has at most eight preoccupied positions; in fact the forced class collision makes it impossible for any second tile to be entirely old, so every arm has a private hole.

## Keep one physical prefix for all those primes

Set C=424S, K=295S with S=170170, the product of primes ≤17 other than 3. This prefix is admissible at every prime: S collapses all the small wheels except 3, the ternary full/alternating phase works since 424≡295≡1 mod 3, and the others cannot fill with 17 addresses. The initial hit inequality C<3K holds. At the selected prime p>19764, S is a unit and the 17 prefix residues are distinct.

A chosen tile scale a at p is realized by an actual mark C+Kt≡a mod p. Set every continuation mark to zero modulo all other primes up to the total address count whenever K is a unit, taking t≡2 mod 3 for the full phase. Where a different wheel prime divides K, either it divides C too (stationary), or it is 59: at 59 every branch has exactly the same eight local continuation positions and the union has at most 25 residues. Thus this wheel needs no CRT constraint. Choose all marks large enough for the strict second first hit. This fixes the prefix independently of p and isolates the single failing wheel p. The result concerns a synthetic admissible bank, not a consecutive-prime realization.
