# Rigidity at the sharp Chan–Pak collision constant

The [sharp square-root collision theorem](https://github.com/eliottcassidy2000/math/blob/612cfdf5880fc59612264b2b642433cedd88307a/research/chan-pak-sevenfold-collision-exact-sharp-constant.md) gives liminf 9/sqrt(124) for d/sqrt(v) in collisions B(v)=B(v+d), B(v)=22(v+1)+9g(v). The proof forces a specific arithmetic shape at that limit, not just a mostly cancelling reversal.

Take a sequence of collisions with v→∞ and d/sqrt(v) bounded. Write s=v₂(d), D=d/2^s; after stripping the common s bits the two addresses are 2a and 2b+1 for large v, by the sign in the count difference. Put n=(D−3)/2 and write n_i,a_i,b_i for their binary digits. Then the sequence attains the sharp limit **if and only if** all the following hold:
* The two full addresses tend to 0 in the 2-adic sense: for each fixed M, both eventually are divisible by 2^M.
* Eventually n=3·2^h for an even h, and h→∞. Equivalently the normalized odd gap D is exactly 3(2^(h+1)+1), not just close to this form.
* The digit sums b_i+1−a_i agree with n_i from the bottom through position h+L for every fixed L, eventually. In particular the binary subtraction needed for the reversed read has no early mismatch. The statement does not require all higher digits to agree.

## Proof

For R(t)=Σ t_i 2^(-i−1), the signed identity from the sharp lower bound gives
```
d²/v = [(n+3/2) (R(b)+1−R(a))]/[22/9+1−R(v+d)+o(1)].
```
Here the o(1) is valid since the known lower bound gives d≫sqrt(v). Put E=R(b)+1−R(a)−R(n)≥0 as in the sign-sensitive proof. The numerator is at least 9/4 while the denominator is at most 31/9+o(1). Equality in the limit therefore forces R(v+d)→0, which is exactly 2-adic convergence of v+d to 0. The odd bit of the stripped larger address lies at position s, so s→∞ also, and v has the same low bits as v+d. This proves the first condition.

Because 9 divides the gap, n≡3 mod 9, so n has at least two set bits. If its two highest bits are separated by g≥2, their contribution alone gives nR(n)≥(2^g+1)^2/2^(g+1)≥25/8. If the two highest bits are adjacent at h and h+1 but a third occurs at i<h, that third reversed digit adds at least (3·2^h)2^(-i−1)≥3 to nR(n). Both give a fixed gap above 9/4. Thus eventually n=3·2^h. The residue n≡3 mod 9 forces h even, since 2^h≡1 mod 3. Also (n+3/2)R(n) is strictly above 9/4 at each fixed h, so h→∞.

For completeness, the digit sums represent n modulo every power of two, by b−a−1=n and the low-bit complement identity for a. The first mismatch at position i has excess +2 (the parity is fixed and the digits range from 0 to 2). If i<h, then E≥2^(−i)−R(n), a fixed positive multiple of 2^(−h); this contradicts nE→0. The first mismatch cannot be at h or h+1 because n_i=1 there. If it is at i≥h+2, every remaining n digit is zero, so 2^(−i)≤E≤2^(1−i). The condition nE→0 is now exactly i−h→∞, with infinity permitted if there is no mismatch. Conversely, the first condition makes the denominator tend to 31/9, and the second and third make the numerator tend to 9/4. This proves the characterization.

This is rigidity of address collisions in the synchronized profile, not a classification of all equal-count tournaments or a prime-coverage result.
