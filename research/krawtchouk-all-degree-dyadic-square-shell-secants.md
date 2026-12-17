# All Krawtchouk degrees: exact dyadic square-coordinate test

This extends [Hadamard's quartic and septic shell isometries](https://github.com/eliottcassidy2000/math/blob/729514c27300eb0ab9ed8506f992658650461ca8/research/krawtchouk-quartic-septic-dyadic-shell-isometries.md) from two probes to an all-degree Lucas criterion. Let m≥3 be odd and 2≤r≤m. For u odd define A_r(u)=K_r(u) for even r, and A_r(u)=K_r(u)/u for odd r, with u=m−2j and the usual shell normalization. A_r depends only on U=u². Choose the unique root u≡1 mod 4 on each square U=1+8z.

Put D=(m−3)/2, t=floor(r/2)−1. Then the following are equivalent:
- t is a binary submask of D;
- every two squared addresses have
```
v₂(A_r(u)−A_r(v)) = v₂(u²−v²)−1 = v₂(z−z′)+2;
```
- (A_r(u)−A_r(1))/4 is a bijective isometry as a function of z∈Z₂.

There are exactly 2^(1+popcount(D)) such weights, in adjacent even/odd pairs. For P_r=r!K_r the loss is v₂(r!)+2 instead of 2. In particular if m≡1 mod 8, every r=2,…,min(9,m) attains that baseline; r=4,7 give the losses 5,6 from the pinned theorem. This measures the amplitude-cancelled ratio only, not recovery of a sign or of separate unrelated amplitudes.

## All-degree proof by a divided secant

Let X be a formal variable and F_v=(1+X)^((m+v)/2)(1−X)^((m−v)/2). Put T=X/(1−X), h=(u−v)/2. Since the two signs are chosen in the same branch u,v≡1 mod 4, h is even. The factor carrying the shift from v to u is (1+2T)^h. Hence
```
(F_u−F_v)/(u−v) = F_v Σ_(j≥1) (2^(j−1)/j) binom(h−1,j−1) T^j.
```
Every term is 2-adically integral. The only terms that can survive modulo two are j=1,2; since h is even their sum is T+T²≡X/(1+X)². Also F_v≡(1+X)^m, so the coefficient of the secant at degree r is binom(m−2,r−1) mod 2.

For even r, Lucas reduces this to binom(D,t). For odd r, dividing by u subtracts K_r(v) in the normalized secant mod 2, adding binom(m,r) to the parity. Lucas and Pascal give binom(D,(r−1)/2)+binom(D+1,(r−1)/2)=binom(D,t). Thus the secant is odd for **every** u,v in the branch exactly in the stated bit cases. Since u+v≡2 mod 4 we have v₂(u−v)=v₂(U−V)−1. If the bit test fails, all these losses are at least one digit larger. An isometry on Z₂ preserving residue classes is surjective at each finite level by counting, proving the bijective assertion.

## Next digit: when separate phase losses can be repaired by one mixed read

For the divided secant modulo four put J=(m−1)/2 and
```
F_*=(1+X)^m − 2J X(1+X)^(m−1);
T_same = T−T²+2T⁴,          T_cross = T+T².
```
The first expression is F_v mod 4 since all v≡1 mod 4. In the divided shift formula the only terms that can survive mod 4 are j=1,2,4, and binom(h−1,3) is odd iff h≡0 mod 4. Accordingly use T_same when z≡z′ mod 2, and T_cross otherwise. For either sector, compute [X^r] F_* T_sector if r is even, and [X^r] F_*(T_sector−1) if r is odd.

This is a complete mod-4 test. Two residues (2,2) give an exact extra digit of loss, so divide the centred coordinate by 8 instead of 4. A split (0,2) or (2,0) cannot be described by a single global valuation shift at this precision. The additional loss applies on just one marked sector. For m=15 the quartic has (0,2); for triangular m=21, r=10 has (2,2). At triangular m=91 the quartic has (2,0) and the sixth degree has (0,2). Their **sum** therefore gives (2,2), a single exact loss-three coordinate after centring; neither of the separate ratios has a uniform loss-three law. I checked 3,016 exact rational secants mod 4 for odd m≤55, and separately checked the triangular examples at 91. An arbitrary next digit can likewise be evaluated by truncating the displayed divided shift once j−1−v₂(j) exceeds its precision.

Three archive moves: [Shannon's carry-digit read](https://github.com/eliottcassidy2000/math/blob/b394291700779c4b6eacc648a78a82688cd31879/research/krawtchouk-carry-digits-adjacent-degrees-and-sharp-prime-power-reads.md) motivates a single-binomial bit test; the [dyadic marked swap cube](https://github.com/eliottcassidy2000/math/commit/7a4e5881d07d3867c32c85978ea86d6e61e8ccab) keeps two observer phases separate; and [the universal mixed shell gain](https://github.com/eliottcassidy2000/math/blob/88cbe1843dea87f0823c19cb847c71eb3886b4bf/research/krawtchouk-blind-free-two-three-mixture-and-sharp-pell-gain.md) suggests repairing complementary deficient channels by one calibrated mixture. These are exact named shell coordinates, not a prime-2 Gilbreath proof.
