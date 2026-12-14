# One prime-power quintic wheel reads the signed Bring elliptic trace

Let F(x)=x⁴(x+1), p>5 prime, and write W_e for the number of values missed by F on Z/p^e Z. Set E:Y²=X³+25X²+200X+400 and a_p=p+1−#E(F_p). The [Bring elliptic wheel formula](https://github.com/eliottcassidy2000/math/blob/cd07650a2fa5cded4b0a2be15a6e549b803f220e/research/gauss_gilbreath_quintic_wheel_bring_elliptic_trace_20261214.md), via the transposition quotient in [Braden–Disney-Hogg §4.5](https://link.springer.com/article/10.1007/s40879-023-00706-0), used two extension-field counts for an unmarked trace read. Here **one residue-ring count** suffices. Z/p²Z is not F_(p²).

## The carry formula

Write W_2=pQ+R with 0≤R<p. Then
```
Q = W_1,
R = 0       if a_p is even,
R = p−1    if a_p is odd.
a_p = 30Q − 11p + 4 + 24[p≡1 mod 5] − 15[R=0].
```
Hence W_2 alone determines the signed trace and the local zeta numerator 1−a_p T+pT².

**Proof.** A simple root of F(x)=t mod p lifts to every target above t. The only critical values are 0 and t_*=256/3125: the derivative x³(5x+4) has critical points 0 and c=−4/5. At zero, x=−1 is already simple. At the other branch, the residual cubic comes from
```
u⁴(u+5)−256=(u+4)²(u³−3u²+8u−16),   u=5x.
```
The three residual roots are simple and distinct from the critical root in good characteristic. As in the linked trace proof, the residual cubic has a rational root iff E(F_p) has nontrivial 2-torsion, i.e. iff a_p is even. Thus the only occupied residue that can fail to lift freely is t_* when a_p is odd. In that case every preimage lies in c+pZ_p. All such points map to exactly one class mod p², because the derivative vanishes at c. This adds p−1 missed targets to p times the already missing residue count. The displayed formula then follows from the finite-field trace identity.

## All higher precisions

For e≥2 let
```
S_e = 1 + (p−1)/2 · Σ_(1≤j, 2j<e) p^(e−2j−1).
```
Then
```
W_e = p^(e−1)W_1 + [a_p odd]·(p^(e−1)−S_e).
```
In the critical chart, F(c+h)−F(c)=h²·(u+hR(h)), with u=F''(c)/2=−32/25 and h∈pZ_p. The unit 1+hR(h)/u has a unique square root congruent to one mod p. Multiplying h by that root gives a bijective change of variable on pZ_p: each next h-digit changes the corresponding next digit of the new coordinate by the same amount. Thus that chart is the unit u times the exact square image of pZ_p. This gives S_e by counting the zero target and square unit classes at each even visible valuation. The branch is still visibly deficient at every e≥2. Consequently Euclidean division of W_e by p^(e−1) gives W_1, and its remainder is zero iff a_p is even. The calculation parallels the [cubic critical-sheet distinction](https://github.com/eliottcassidy2000/abstract-structures/commit/9c64011ecc48b9a9bee5cace45b9be47d8aa8448), except the quintic actually has primes with **no simple sheet** at the critical value. The unmarked lift then retains the branch bit.

**Exact replay.** Enumerated the polynomial image over 28 prime fields p=7 through 127, the corresponding moduli p², and 11 moduli p³ with p≤43 (421,577 input residues total). Compared the inferred trace with literal elliptic point counts and checked the full carry formula. At p=7 the counts are W_1=3,W_2=21 and a_p=2; at 11 they are 3,43 and a_p=−3. Distinct remainder behavior reveals the bit even though the two base missed counts are the same. This is a local point-count read, not a statement about prime subsequences, GRH, or the supply of consecutive-prime patterns.
