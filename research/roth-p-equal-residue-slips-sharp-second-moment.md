# At p equal-residue slips, the second moment forces the charge

The [fewer-than-p slip theorem](https://github.com/eliottcassidy2000/math/blob/1c88e70dff3419a23d0eb8df62c1884db87a130c/research/roth-witt-slip-packets-sharp-finite-field-moment-rule.md) uses the respective group multiplicities as units. Here exactly p slips share one nonzero residual unit. All their residual power sums vanish; nevertheless a second coefficient modulo p² forces an exact bound.

Let p be odd, k≥2, D=p^(k−1), e≥1 and write the p displacements as p^e u_i for units u_i≡u mod p. In the balanced p-small-shift-invariant degree-D overlap, the optimal scalar valuation for x^(D−p) times their literal root product is
```
   max(0,k−2−2e).
```
Optimizing is over lifts of the fixed common unit residue. A fixed bounded integer packet attains it at every precision.

Write u_i=u+p v_i. If the first elementary coefficient E_1 has valuation exactly one, its term forces max(0,k−2−e), at least the stated charge. Otherwise sum_i v_i≡−u mod p. Then
```
  E_2/p ≡ ((p−1)/2)u² + (p−1)u sum_i v_i ≡ u²/2 (mod p).
```
So the second elementary coefficient has exact valuation one; the shift test on the x^(D−2)y² slot requires coefficient divisible by p^(k−1), forcing max(0,k−2−2e). This is valid for p=3 as well. Conversely take p−1 copies of any fixed integer lift u and one copy (1−p)u. Their sum is exactly zero. All E_j for 2≤j<p are divisible by p, since the roots have the same residue and p divides binom(p,j). These terms cost no more than the second one. The final term j=p is a unit before multiplying by p^(ep), but its index receives an extra freely hidden digit (its threshold is at most k−2); it cannot exceed the second-term charge. Thus the lower bound is attained.

For p=3 and e=1, (1,1,−2) needs a factor of 3 at k=5 even though all residual phase moments vanish, and it needs exactly 3^(k−4) for k≥5. This case illustrates a different threshold from the quartet conic: the residual condition does not fail, but its first lift to p² reintroduces the obstruction. The [weighted short overlap](https://github.com/eliottcassidy2000/math/blob/ae7753279818d2154598f13e26411b9a4f4c74be/research/witt-multislot-truncated-overlap-exact-smith.md) supplies the per-index price. Nothing here identifies these equal-residue packets with the Roth terminal witness.
