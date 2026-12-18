# Exact eventual primorial thresholds, with a mod-four height correction

[Euler's primorial order law](https://github.com/eliottcassidy2000/math/blob/2c1907a916120e092f7ccee250fd716f809cda53/research/gilbreath-fixed-peak-primorial-phase-exponent.md) gives r(Y)=κ(Y)+O(1). The transition heights are in fact exact once the kth prime exceeds 600000. Let P be the kth primorial and Q=P/2. The least peak allowing a reduced denominator with **at least k distinct primes**, across the 64 masks, is
```
Y_k = (P+30)/4    if Q ≡ 1 (mod 4),
      (P+90)/4    if Q ≡ 3 (mod 4).
```
For every fixed weight-four mask it is instead P/2+3. The other fixed-mask thresholds are given below. These are all-wheel lift thresholds for the exponent of the fixed-peak count, not statements about actual prime gaps.

## The first possible block sum, and why it is decisive

Write U,V even, δ=V−U and B=8U+wδ for mask weight w. The legal weights are 2,4,6. Every prime dividing the reduced denominator divides h and hence B, and therefore B has at least k prime divisors. Moreover B is a multiple of 4. For w=4 it is a multiple of 8. Thus the minimum possible B is e P, with e=2 for w=2 or 6, e=4 for w=4. Equality forces the first k primes as the denominator support.

Any strictly larger permitted B is at least
```
min(2eP, e P_(k−1) p_(k+1)).
```
If the radical of B is the first k primes, the multiplier is a multiple of e, so the next multiplier is at least 2e. Otherwise, with 2 still in the radical, its radical is at least P_(k−1) p_(k+1). Since the peak is always at least B/8, this next candidate already exceeds eP/8 plus 158 when p_k>600000. All constructions at B=eP cost at most 158 above eP/8. Therefore one need only optimize the parity and the flat restrictions at that first B, rather than guess a nearby CRT translation.

## Weight two and six

For weight six, swap U,V and complement the mask, which preserves B, admissibility, and the peak. Work with w=2. Let m be 30 or 210 according as the mask does not or does saturate the flat 7-wheel. Every legal weight-two mask saturates at 3 and 5 ([exact flat census](https://github.com/eliottcassidy2000/math/blob/eb2e4f644ea5ac51d65a61f6b9be1244302df2a7/research/gilbreath-all64-rational-phase-lift-minimum-drift.md)), so m must divide δ. At B=2P, even U forces δ≡2Q mod 8. With δ=mt, this says (m/2)t≡Q mod 4. Let q in {1,3} be the resulting residue of t. At fixed B the peak is
```
P/4 + 3δ/4 if δ>0, or P/4 + |δ|/4 if δ<0.
```
If q=3 use t=−1, giving peak P/4+m/4. If q=1 use t=1 or −3, either giving P/4+3m/4. These are optimal over all integers t in the same residue. They give positive even heights at our large P. Take h=|δ|P, so the phase is ±1/P and the drift prime support is exactly the first k primes. All flat primes pass by construction (every p≥11 has just eight partial offsets). Every nonflat prime exceeds 600000, so passes by the [uniform eight-shift Weil tail](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md). The alternative m=210 cannot beat m=30, since its smallest surcharge is 52.5 while the other's largest is 22.5. For example mask 9 realizes m=30. With m=30, q is 3 for Q≡1 and 1 for Q≡3, proving the displayed all-mask thresholds.

## Weight four

Here the census gives only flat saturation at 3. At B=4P, even U forces δ≡2 mod 4 and the flat 3-wheel requires 3|δ, so the minimum |δ| is 6. The peak is B/8+|δ|/2=P/2+3. Again h=6P gives denominator exactly P and passes all wheels. This also shows why the factor of two separating the weight-four and the all-mask thresholds is unavoidable, not a CRT search gap.

For a very large fixed Y, r(Y) is thus the largest k whose corrected threshold lies below Y. In particular r(Y)≤κ(4Y), with equality except in the short interval from P_k/4 up to the corrected threshold whenever k=κ(4Y) is sufficiently large. No claim about uniform asymptotics in the simultaneous X,Y limit is needed.
