# Exact ramified norm at 3, with the marked d-unit as a branch selector

Euler's [signed first-digit calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049156026889) comes from an exact local normal form, including the side condition that the *same* d remains fixed. On the collision branch let r_2/r_1=b and r_3/r_1=c, with b,c∈1+3Z_3. Write t=√c with t≡1, and set
```
 U=(b−t) sqrt((1+t^(−2))/(2b)),
 V=(t−1) sqrt((1+(t−1)²/(6t))/t),
```
choosing the square roots that are 1 mod 3. Then (b,c) ↦ (U,V) is a bijection from (1+3Z_3)² onto (3Z_3)² and
```
                     T−9 = 2(U²+3V²).
```
This is the exact ramified norm from Q_3(sqrt(−3)), with a fixed factor 2.

## Exact normal form

The reciprocal invariant is T=(1+b+c)(1+1/b+1/c). For fixed c=t², regroup the b term with its reciprocal and subtract their common minimum:
```
 T−9 = (1+c^(−1))(b−t)²/b
        + (t+t^(−1)−2)(t+t^(−1)+4).
```
The second product equals 6(t−1)²/t · (1+(t−1)²/(6t)). Thus the displayed changes give the identity. To see invertibility write t=1+3z and b=1+3w. The square-root arguments are restricted integral power series congruent to 1 mod 3, including (t−1)²/(6t), which is in 3Z_3. Hence V/3 is z plus a power-series correction divisible by 3, and for fixed z, U/3 is w−z plus such a correction. Each is a bijection by elementary digit-by-digit lifting; the derivative mod 3 is 1. Also c↦t is bijective on 1+3Z_3.

## Keep d fixed rather than rescaling it away

Assume v_3(d)=1 and put δ=d/3. To recover the normalized triple it remains to solve
```
             r_1²=(1+b+c)/(d b c).
```
Since (1+b+c)/3 ≡ 1+w+2z ≡ 1+U/3 mod 3, this quotient is a unit square exactly when u=U/3 ≡ δ−1 mod 3. If it is, both signs give the required marked triple r_1(1,b,c); otherwise that ratio chart cannot be used at this d. Put v=V/3. The exact equation and guard are now
```
            (T−9)/18 = u²+3v²,      u ≡ δ−1 (mod 3).
```
Thus when δ≡2, a nonzero shift T−9 is attainable on this collision chart if and only if its valuation is 2 and its first nonzero ternary digit is 2. Indeed the right side is a unit congruent to 1, and a unit with that residue has a unique square root congruent to 1. When δ≡1, a nonzero shift is attainable if and only if its valuation is at least 3 and its first nonzero digit is 2; zero is attainable as well. For sufficiency, a 3-adic number of positive valuation and first digit 1 is represented as u² if the valuation is even, or as 3v² if odd, with u≡0 in both cases. Necessity follows because the valuations of the two nonzero terms have opposite parity and cannot tie, and the dominant term has leading digit 1. This supplies an all-depth local converse for the fixed smaller 3-adic divisor, not a global rational lift.
