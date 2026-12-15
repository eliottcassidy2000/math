# The critical angular Smith step is a split, not an insertion

Continue the [rank-two three-band proof](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) at the exact boundary of its long-summand insertion argument. Let |D|=p^n, n≥2, p odd, and take the self-dual angular weight j=(p−1)/2. Compare the angular matrices for
```
B_old = C_(p^(n−1)) × D,     B_new = C_(p^n) × D.
```
If the old central multiplicity at exponent n−1 is m, the new exponents n−1 and n both have multiplicity **(m+p^n)/2**. All old multiplicities at s≤n−2 stay put, and all old multiplicities at s≥n rise by one. Thus the center splits before the stable insertion regime starts.

Indeed quotient truncation mod p^(n−1) says the low multiplicities agree, since the two group quotients are the same. Self-reciprocity reverses the old spectrum around maximum 2n−2 and the new spectrum around maximum 2n−1, so all old exponents ≥n move up one. The new middle two must be equal. The cyclic-mark counts differ by p^n: identify the old group with the subgroup whose first coordinate has order ≤p^(n−1). All elements in the complement have order p^n (the depth of D is at most n), so the number of new cyclic marks is φ(p^n)|D| divided by φ(p^n). The two remaining multiplicities must absorb exactly the old middle weight m and these p^n new marks. As a byproduct m is always odd.

At other angular weights j the same argument gives the same combined middle multiplicity m+p^n, and complementary weights interchange the two middle counts, rather than forcing their equality. It identifies one specific remaining scalar datum.

For p=3, D=C_9², the old Smith profile is
```
3 20 50 65 50 20 3
```
and the boundary formula gives
```
3 20 50 73 73 50 20 3.
```
Both agree with direct p-adic pivot checks using the independently published replay from the rank-two note with input [3,2,2] and [4,2,2]. This is a scalar observer law, not an integral basis or a projective Lean lift.
