# Even palindromic prime packets cannot reset either normalized Gilbreath rail

This is the exact symmetry obstruction behind the nonpalindromic prime examples in the [physical capacity census](https://github.com/eliottcassidy2000/math/commit/1154a044652470360333d357828a7ad8c22a41b6). It extends [the offset-shear test](https://github.com/eliottcassidy2000/math/commit/cf12bf6c912c42f406637cdb8146148661bf92f9) and [Hadamard’s successful fixed-entrance shear](https://github.com/eliottcassidy2000/math/commit/321be9e74dffbf9b407326f46881203f502ccfed). Here an obstruction applies to every shear of an even palindrome, at every width.

**Theorem.** Let w be a positive palindromic half-gap row of even length 2m. It passes the wheel at 3 if and only if each gap is a multiple of 3. Accordingly, if it passes, its physical common suffix cannot merge the first two points on either normalized parity rail. This applies to every actual such consecutive-prime packet above 3. It does not preclude a palette reset on an arbitrary translated rail.

**Proof.** Write r_j=2Σ_(i<j)w_i for the prime offsets and T=r_(2m). Palindromicity says r_(2m−j)=T−r_j. Because the length is even, the fixed center r_m=T/2 belongs to the offset set. Modulo 3 the reflection fixing r_m swaps the two other classes. Any visit to either class therefore means all three classes were visited, forbidden by the wheel. Thus every offset equals r_m mod 3, so every successive difference 2w_i is zero mod 3. Conversely this gives a singleton offset class. All physical drivers inherit divisibility by 3. The sign classes x~±x mod 6 are permuted by each fold with such a driver; therefore 0 vs 2 and 1 vs 3 can never merge. A uniform translation preserves palindromicity, so no arithmetic shear can escape both constraints.

The odd/even distinction is exact at the wheel: for an odd palindromic length, the same reflection fixes a residue c=T/2 mod 3, but its fixed real midpoint need not be a vertex. A nonconstant offset pattern therefore passes if and only if no offset equals c, leaving only the reflected pair of classes. For any odd prime q, even palindromes contain the fixed residue and visit other classes only in pairs, so at least a full pair must be absent for admissibility.

## Complete width-four classification at the capacity six

Write a positive width-four physical row as (a,v,w,a). The next two outer differences coincide, so either v=w or v+w=2a. For a nonpalindrome, up to reversal its form is (a,a−b,a+b,a) with 0<b<a; the common drivers are (a,b,b,0).

At either q=3 or q=5, this nonpalindrome passes if and only if q divides a or q does not divide b. In fact without the alteration at the middle cut its half-offsets would be a·(0,1,2,3,4); the actual half-offsets replace the j=2 entry by 2a−b and retain all others. If q|a, there are only two possible residues. If q∤a, the four unaltered positions cover all classes except 2a (at q=3 they cover the two different classes 0,a; at q=5 they cover four). Thus the alteration passes exactly when b is nonzero mod q. Reversing replaces b by −b, which gives the same criterion. These are all odd wheel primes to check at this width.

To reset six normalized heights of parity p, the first driver must be the exact midpoint a=5+p, reducing six heights to the three odd heights {1,3,5}. The repeated pair can merge these only with b=2. No palindrome can achieve a nontrivial reset and pass mod 3. Since b=2 passes the nonpalindrome criterion, up to reversal the unique full-wheel maximizer is (5+p,3+p,7+p,5+p).

| Parity p | Ordered maximizing half-gaps | Allowed starts mod 30 |
|---:|---|---|
| 0 | (5,3,7,5) | 1,7,13 |
| 0 | (5,7,3,5) | 7,13,19 |
| 1 | (6,4,8,6) | 11 |
| 1 | (6,8,4,6) | 1 |

Both forward shapes occur in the finite consecutive-prime replay (starts 15091 and 352181). Necessary advice for any physical driver-order graph: at even width, an equal-edge positive reset certificate for primes must use the *nonpalindromic* lifting branch; searching only symmetric boards cannot find it. This is still a condition on local prime packets, not a bound on the anchored Gilbreath apex.
