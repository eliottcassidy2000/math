# Odd-square aliquot lifts: two exponent rungs cannot both deepen at 11

Extension of the [3–11 odd-square calculation](https://github.com/eliottcassidy2000/math/blob/5b6c30fefcff88e92db385526ac3c2e535ea54f3/research/hardy-odd-square-aliquot-3-11-first-primitive-digit.md), independent of Henriksson's Selberg construction.

Let p,q be distinct odd primes with h=ord_q(p)>1, set w=v_q(p^h−1), and for a,b≥1 write e=2a+1, B=2b, Q_B=σ(q^B). The exact identity for s(n)=σ(n)−n is
```
s(p^(e−1)q^B) = Q_B/(p−1) · (D_B p^e−1),
D_B = 1−((p−1)/p) q^B / Q_B .
```
Q_B and p−1 are q-adic units. Modulo q this requires h|e; an even h permits no lane. For odd h and e=h t, the q-adic logarithm on 1+qZ_q is an isometry. The log of p^h has valuation w; the log of D_B⁻¹ has valuation B. If B<w the valuation of s is exactly B on the lane. If B≥w there is one center t_B=log(D_B⁻¹)/log(p^h) with valuation B−w, and the aliquot valuation is w+v_q(t−t_B). The oddness of t does not remove any residue class modulo a power of q.

**Separation along the square axis.** For B<B', the difference D_B−D_B' has valuation exactly B. Thus the two unit multiples D_Bp^e−1 and D_B'p^e−1 differ at valuation exactly B. Their valuations agree if either is below B; if either exceeds B, the other is exactly B, so both cannot exceed B. When both centers exist, the same separation is v_q(t_B−t_B')=B−w. This is at fixed a, not a claim about complete aliquot orbits.

**The (2,3,11) example.** Take p=3, q=11, h=5 and w=2 because 3^5−1=2·11². For B=2, the logarithm ratio reduced mod 11 after division by 11² is (2/3)/2≡4, so a≡37 mod 55 gives the third digit. For B≥4 the center is 0 mod 11, so these b acquire the third digit exactly at a≡27 mod 55 (equivalently 55|2a+1). The two third-digit lanes are disjoint. More generally t_(2b)/11^(2b−2)≡4 mod 11 for every b. Exact integer checks evaluated 3,000 valuations for 1≤a≤600, 1≤b≤5 and 5,400 pairs of rungs with smaller B<8 (valuations truncated at eight). The proof does not rely on this finite range.
