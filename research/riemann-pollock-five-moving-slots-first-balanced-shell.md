# Moving the fifth slot repairs exactly one early balanced defect

The [four-slot FCC calculation](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/research/riemann-pollock-fcc-mixed-sheets-and-first-integer-shell.md) freezes the fifth summand. Now let **all five** slots move, keeping their total index sum 5m. For m≥3 and F(u)=(u³−u)/6, the only excesses D=sum F(u_i)−5F(m) in [0,4m) are
```
0, m, 2m, 3m−1, 3m+1, 4m−1.
```
Thus moving the fifth while holding the total fixed repairs exactly one value in this window; in particular m+1 still does not occur.

Put v_i=u_i−m. All u_i≥1, and sum v_i=0. Write Q=sum v_i², C=sum v_i³. The excess is mQ/2+C/6. Also 6D=sum v_i²(u_i+2m), so D>mQ/3 unless Q=0. In the stated window Q<12, and Q is even because Q≡sum v_i mod 2. The small shells are exhaustive:
- Q=0,2,4: the only nonzero entries are equal numbers of +1 and −1, so C=0.
- Q=6: the only shape up to permutation and overall sign is (2,−1,−1,0,0); C=±6.
- Q=8: either (2,−2,0,0,0) or (2,1,−1,−1,−1) and its negative; C=0 or ±6. Only the negative of the second shape lies below 4m.
- Q=10: at most five entries imply either a 3 and a 1, which cannot sum to zero, or two 2's and two 1's in absolute value, which must cancel in pairs. Thus C=0 whenever this shell exists.

All six values have witnesses with u_i≥1; the improvement 4m−1 has the explicit five-slot representation with indices (m−2,m−1,m+1,m+1,m+1). The four-slot test cannot produce it. This is an exact positive equality and impossibility statement for a restricted chart, not a counterexample to Pollock. It also shows why moving the fifth together with a change of total is genuinely different from just moving it inside the first balanced simplex shell.
