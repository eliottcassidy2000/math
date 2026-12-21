# Three more infinite four-factor trace families with first width re-entry at 2P−1

Using [Neményi's short/long moment tests](https://github.com/eliottcassidy2000/math/blob/b471a4620ceff15b4dc8c6058ed26d306d6976e3/research/nemenyi-gilbreath-four-factor-reentry-3-7-2047.md) and [Weil's interpolation and run correction](https://github.com/eliottcassidy2000/math/blob/698723315b4d105d2343609e1f14e67fe32fc2e0/research/weil-gilbreath-infinite-four-factor-reentry-3-7-31.md), the four-factor signed trace word with any of the following three-factor bases and any compatible fourth period q=2^d−1 first re-enters at width **2P−1**, where P is the product of the four periods:
```
(3,7,8191)
(3,31,2047)
(7,31,2047).
```
Here d>1 and compatible means gcd(q,Q)=1 for the base period Q. The width test requires **all cyclic translates** of the spatial trace word to meet the strict-half weight cap. Hence it applies to full-phase overlap cycles. A physical temporal orbit need not run through all spatial translates if its phase advance has smaller order; nothing here excludes an earlier re-entry on such a proper orbit. There is no assertion of prime realization.

## Moment test and exact finite conditions

Write M(t) for the sum of squared length-t signed window sums over all Q phases of the three-factor base, and V(t)=M(t)−t²/Q (Q-periodic). For L=qa+b, grouping tap pairs by residue mod q gives the fourth-factor moment
```
M4(L)=(q+1)[(q−b)M(a)+b M(a+1)]−M(L).
```
The excess E(L)=M4(L)−L(P−L+1) is symmetric under L↔P−L. At width 2P−L, strict-half weight means all complementary length-L sums are at most 1: the full signed period sum is +1, and a width-(2P−L) sum equals 2 minus its complementary sum. If all sums are at most 1, their total is L and they are bounded below by −L, so multiplying the differences from these two endpoints gives E(L)≤0. Equality cannot pass for 2≤L≤P−2 because all window sums would lie in {−L,1}, both values must occur and consecutive windows differ by at most 2. P+1 fails because some sign is negative; 2P−1 passes because a complementary length-one sum is always ≤1.

For 2≤L<q, E(L)=L(L+Q−1)−M(L), which increases on a fixed residue class mod Q for L≥2. The base checks below give nonnegativity for all these L. For q≤L≤P/2 write y=L/q, u=b/q, A=1−1/Q, and I=(1−u)M(a)+uM(a+1). Then
```
E(L) = q²[I+A y²−Qy]+q(I−y)−V(L).
```
The tabulated lower bound at integer endpoints is A for the square bracket; interpolation costs at most A/4, and I−y≥0. In particular E≥−max V. With D equal to the sum of the four trace degrees, the recurrence polynomial has degree D and value 1 at 1. A run of D+1 negative signs would violate the recurrence (the binary bits would all be 1). Thus a passing window bound of 1 gives an improvement to the allowed moment of 2 floor(L/(D+1))(P−L), and separately the expression with L replaced by P−L. If q≥D+1 and q(Q−1)q/(D+1)>max V, both improve by more than the possible negative excess on the whole middle range. Indeed 2 floor(z)≥z for z≥1, and L(P−L)≥q(P−q). The inequality increases in strength as d grows.

## Certified base tables and the small fourth factors

All three bases give minimum L(L+Q−1)−M(L)=0 over 2≤L≤Q+1. Over 1≤a≤ceil(Q/2), the minima of M(a)−a and of Q M(a)+(Q−1)a²−Q²a are both Q−1. The remaining constants are:
```
base                 Q       Q max V            run bound works for d>=
3,7,8191           172011    1767583053253776                11
3,31,2047          190371    2176554671267520                13
7,31,2047          444199   25396982364055680                13
```
Below those thresholds the compatible exponents are respectively (5,7), (3,7,9), and (2,4,7,8). Direct full half-range scans give min E=0 except in the last family at d=4,7. Those scans have 211 and 794 negative widths with minima −16,716 and −82,824. Their minima after adding the smaller of the two orientation-specific run corrections are **13,325,384** and **451,305,044**, both positive. The short cases therefore pass the proof of exclusion as well.

Exact replay: for each subset of the three base periods let g be their product and w be the product of their (p+1), with sign (−1)^(number of excluded periods). Then M(t)=Σ w[g floor(t/g)^2+(2 floor(t/g)+1)(t mod g)]. For long arguments t=fQ+r compute M(t)=f²Q+2fr+M(r). Use integer arithmetic for both base table products with Q and the finite scans. In the bounded scans here the raw moment and excess calculations stay within the exact-integer range of a double; the base products for checking Q max V were evaluated with BigInt, not rounded. Compute both re-entry orientation bounds even though the uncorrected excess is symmetric. This qualification matters for near-half windows of clocks with the shorter fourth factors.

These are width thresholds for three additional families of binary trace words. They do not classify all four-factor bases, all sparse overlap transients, or any prime-ending tape.
