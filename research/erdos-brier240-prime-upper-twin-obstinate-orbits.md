# Six translated twin-obstinate orbits with a prime upper member

In the [24 twin-obstinate progressions](https://github.com/eliottcassidy2000/math/blob/48ef4186e3bb8f9622676e01ad9d78bab9cd7c99/research/erdos-brier240-twin-obstinate-gluing.md), the lower member N can never be prime: if it were, N+2 would equal that prime plus 2. But the upper member can be prime. Independent translations of the two signed clocks give exactly **12,672 distinct reduced upper-member classes** in the following explicit family. Consequently each class contains infinitely many primes P such that **both P and P−2 are obstinate**, by Dirichlet's theorem. No simultaneous two-prime assertion is involved.

Keep the sign bank assignment of that note, and let X_+ and X_- be its marked target residues modulo the respective products Q_+, Q_-. Translate their exponent origins independently by even a,b modulo 240 (even shifts retain the common q=3 mark). Combine
```
N     ≡ 2^a X_+ (mod Q_+)
N + 2 ≡ 2^b X_- (mod Q_-)
N     ≡ 1       (mod 2).
```
The upper residue is automatically a unit at every minus-bank prime. At a plus-bank prime q it is a unit exactly when 2^(a+s_q)≠−2 mod q, where s_q is the unshifted marked plus phase. In all 24 templates the only even-shift exclusions are a≡6 mod 10 (q=11) and a≡10 mod 30 (q=331). They are disjoint and exclude 24+8 of the 120 even shifts, leaving **88**. The minus periods have lcm 48, so its 120 even labels give **24** distinct phase shifts. Neither bank hits an equality exception under any such shift: for each accepted translate T, no 2^n+q≡T occurs modulo its full bank product over one period. In fact this equality test is translation-invariant as a test family only when moving q too; here we checked the *fixed* integer q at every translate.

Enumerating 24·88·120 labelled assignments and deduplicating the pair (least odd residue, modulus) gives 12,672 classes, or six disjoint translated families of 88·24. The least N in this family (not claimed prime or globally least) is
```
16601394585060285639533224309613902266358314032901131
```
with step
```
81420286716504233181663290937363683460661484001683589570
```
Its plus-bank phases use shift a=20 and minus-bank phases use b=10. For exact replay, generate the two side banks as in the twin note. For each bank, compute the powers of 2 modulo its product for n=0,…,239. Then for every even shift keep the translated residue if none of its differences from the bank's primes lies in that power set; on the plus side also drop nonunits after adding 2. Glue the two resulting lists by CRT and deduplicate. Explicitly, for translated residues l (plus) and u (minus), take N=l+Q_+ t with (Q_+/3)t=(u−2−l)/3 modulo Q_-/3. Check N≡l mod Q_+ and N+2≡u mod Q_- before choosing the odd representative. The unshifted phase tables, periods, and equality conventions are all the same as in the twin note. This uses independent translations of two marked covers, rather than a common dihedral action on a Brier coefficient.
