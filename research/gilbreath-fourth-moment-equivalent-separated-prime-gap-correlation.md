# The crossing tail reduces to four separated marked prime gaps

The [sliding fourth-moment crossing test](https://github.com/eliottcassidy2000/abstract-structures/blob/01e6b4b4efed5cd0eaf4188db19a7758728942ac/abstract-concepts/gilbreath-crossing-tail-sliding-moment-test.md) admits an exact reduction: only **four nonmeeting gap edges** require an arithmetic estimate. Repeated edges and distinct edges sharing a prime endpoint can be charged without assuming even a separate second-moment bound.

For signs z_1,…,z_l, put S=Σ z_i and
```
Q_l = Σ_{i<j<k<m; j≥i+2, k≥j+2, m≥k+2} z_i z_j z_k z_m.
```
Take any average over windows (uniform sliding, cyclic, or any probability weights). There is an absolute constant such that
```
|E S^4 − 24 E Q_l| ≤ C l² + C l E S².
```
Consequently `E S⁴=O(l²)` is **equivalent** to the one-sided estimate `E Q_l≤O(l²)`, with constants uniform over any family of tapes and lengths. This restriction to a one-sided separated-edge correlation sum is the new equivalent target, not a proved bound for primes.

## Charge the shared-endpoint terms

Let A=Σ_(i<j) z_i z_j=(S²−l)/2 and T=Σ_(i<l) z_i z_(i+1). Expanding exactly by repeated indices gives
```
S⁴ = 3l²−2l +(12l−16) A + 24 Σ_(i<j<k<m) z_i z_j z_k z_m .
```
To isolate adjacent indices among distinct quadruples, expand TA. Terms in which the pair from A meets the adjacent pair from T number O(l²) and each has absolute value one. The surviving product of four distinct signs counts its increasing index set with multiplicity equal to the number of adjacent pairs in that set. Quadruples with at least two adjacent pairs number O(l²): either there are two disjoint adjacent pairs, determined by their starts, or an adjacent triple and one additional index. So if R denotes the sum over distinct quadruples with at least one adjacent pair,
```
R = T A + O(l²),  |R| ≤ (l−1)|A| + O(l²).
```
Substitute in the exact expansion and use |A|≤(S²+l)/2. This proves the deterministic comparison before averaging. Now E S²≤(E S⁴)^(1/2); under the proposed upper estimate for E Q_l, the inequality for y=(E S⁴)^(1/2)/l takes the form y²≤C'+Cy and forces y=O(1). Conversely the fourth moment and the same comparison give |E Q_l|=O(l²), including the lower bound. For l<7 the separated sum is empty as expected.

## Prime-side form without repeated endpoints

For odd primes p_i let χ₄(p)=(-1)^((p−1)/2). Against a fixed alternating template, the gap-match sign is Z_i=(-1)^i χ₄(p_i)χ₄(p_(i+1)), up to a global sign. A product of four signs is unchanged by that global sign. For four separated indices it is the character of the eight distinct prime endpoints with coefficient (-1) raised to the sum of the four gap indices. Thus the exact target is the signed, prime-indexed sliding average of this four-gap sum, needed only for dyadic window lengths in the crossing-tail theorem. It is not a claim about four independent prime gaps, nor a sum over arbitrary eight prime locations. The four edges still refer to actual *consecutive* primes at their own locations.

This also constrains any prospective use of prime tuple asymptotics: an argument can't substitute a bound for the signed sums of adjacent edges for the separated correlation, and it need not prove a separate bound for lower-order collisions. The [long-lag Chowla energy](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md) analogously discards short overlaps only after charging them; [paired Mellin endpoint frequencies](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) make the cross-endpoint mark explicit; the [Petersen optimal-bank census](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) gives a separate incidence calculation where shared tests carry multiplicity rather than independence. The reduction proves neither the crossing tail on primes nor the integer Gilbreath wall.
