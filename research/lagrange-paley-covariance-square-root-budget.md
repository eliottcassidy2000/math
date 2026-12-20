# The first-harmonic Paley decoder has a square-root sample budget

For ordinary split Paley elliptic curves over F_q, q≡3 mod 4, let C_N be twice the average product of the two normalized traces over the first N odd extension degrees. The target is +1 (same signed clock), −1 (opposite sign in the same field), or 0 (distinct Frobenius fields). [Euclid's full-two-torsion lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/7c81b4ad7a5b0cb7cc4843238caa3971a57884c0/abstract-concepts/paley-full-two-torsion-one-harmonic-frobenius-decoder.md) established this trichotomy and the sufficient cutoff q/6. Keeping both numerators in the sine bound instead of estimating each by one improves it to **N > 2√q/3**. The square-root order is necessary for this specific nearest-value decoder, even along primes and with actual split cubics. This concerns a pooled correlation statistic, not how many exact labeled traces are needed, and not BSD.

## Upper bound

Changing the sign of either base trace changes the sign of every odd-extension trace, so take positive traces t≥u>0. Then t and u are multiples of four, since full rational two-torsion divides the curve order by four and q≡3 mod 4. Write cos θ=t/(2√q), cos φ=u/(2√q), with 0<θ≤φ<π/2. The odd average of cos(dv) is A_N(v)=sin(2Nv)/(2N sin v), with the continuous value when appropriate.

For different fields, t>u. Product-to-sum gives C_N=A_N(θ+φ)+A_N(θ−φ). Keep the sum of the denominators' reciprocals together:
```
sin(θ+φ)+sin(φ−θ) = 2 sin φ cos θ,
sin(θ+φ) sin(φ−θ) = (t²−u²)/(4q).
```
Hence |C_N|≤(2√q/N)·t sin φ/(t²−u²)≤√q/(3N). For the last step fix t, maximize at u=t−4, then maximize t/(8t−16) at t=8.

For the same field, after matching signs the error from one is |A_N(2θ)|≤q/[N|t|√(4q−t²)]. Here 16≤t²≤4q−12 because t is a multiple of four and q≡3 mod 4. The concave product x(4q−x) takes its minimum on that interval at an endpoint and is at least 48(q−3) for q≥7. The same-field error is also below √q/(3N). The bounds apply after undoing any initial sign change, so nearest-value rounding is valid once the stated cutoff makes the errors less than 1/2.

## Genuine slow examples and an asymptotic obstruction constant

For every prime q≡3 mod 4 with q>16 there are ordinary elliptic curves with base traces 4 and 8 and full rational two-torsion. In each ordinary isogeny class choose a curve with maximal endomorphism order using [Waterhouse's classification, Theorems 3.13 and 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf). If π has trace t, then (π−1)/2 has integral trace (t−2)/2 and integral norm (q+1−t)/4 and lies in that order. Thus π−1 kills the two-torsion. A monic split cubic model exists in odd characteristic, and a nonsquare twist gives the opposite signed clock without losing the rational two-torsion. The two trace magnitudes 4 and 8 necessarily have different fields by the full-two-torsion lemma above.

Let c be the limiting ratio N/√q and put sinc(x)=sin(x)/x, with sinc(0)=1. The trace-4 self-pair gives C_N→1−sinc(8c), or its negative for the twist pair. The trace-4 versus trace-8 pair gives
```
C_N → sinc(4c)−sinc(12c) = 4 sin³(4c)/(12c).
```
These limits follow directly from A_N and θ_t=π/2−t/(2√q)+O(q^(−3/2)) at fixed t. Along the same prime sequence they hold for any N/√q converging to a bounded nonnegative c, including c=0.

Let γ≈0.50032437 be the descending solution in (0.5,0.51) of 4 sin³(4γ)/(12γ)=1/2. For c≤0.225 the self-pair limit is below 1/2 (sinc is decreasing up to 1.8 and sinc(1.8)>1/2). For 0.225≤c<γ the different-field pair limit is above 1/2: sin³(x)/x is unimodal for 0<x<π because x cot x decreases, and the value at c=0.225 is already above 1/2. Thus by taking subsequences the least uniform rounding budget has liminf at least γ times √q along these primes, and the upper coefficient is 2/3. It remains open whether either bound gives the exact uniform constant. The lower bound is for the specified rounding statistic, not for methods that inspect the individual base traces.
