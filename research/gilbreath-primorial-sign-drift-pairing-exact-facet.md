# Exact sign pairing in the primorial drift window

The [signed entrance table](https://github.com/eliottcassidy2000/math/blob/40e52ee362df4fcd5e08e0f1991f3e513bb5c1ac/research/gilbreath-primorial-signed-entrance-window-second-count.md) lists the two signs once both are activated on a fixed weight-two or complementary weight-six mask. One least-drift multiplier is m, the other 3m (m=30 or 210 in that table). In addition to the asymptotic agreement of their shell counts, there is an exact pairing preserving each least drift, with all excess phases lying on a named facet.

Indeed, pair a phase on the expensive sign with denominator b to the cheap sign with denominator 3b. Both have the same least drift 3mb. The prime 3 is in the fixed support P, so this preserves the radical and all exponent coordinates except that for 3. Conversely a cheap phase can be paired exactly when its denominator's exponent at 3 is at least two. This is a genuine injection on the admitted signed reduced phases, preserving the drift but not the phase, initial tape, or the peak at which each sign was first activated. The same pairing works inside **any** set of drift values, no matter how thin. For weight four the multipliers match and the signs pair with identical denominators, with no excess.

## Exact residual count and its shell law

The unpaired cheap phases have e_3=1 and hence least drift
```
3m product_(p|P, p≠3) p^(e_p),    e_p≥1.
```
Thus at each drift, the sign imbalance is zero or one; in a range it is exactly the ordinary fixed-support count on those k−1 primes. For k≥3, T=log X, W=product_(p|P) log p, the [effective thin-shell bound](https://github.com/eliottcassidy2000/math/blob/9ced5249f74edbae7a647169daff12a2badfe64e/research/gilbreath-fixed-support-thin-log-shell-effective-law.md) yields
```
cheap count − expensive count
 = h (log 3) T^(k−2)/((k−2)! W)
   + O(T^(k−2)/log T)
```
for shell (X exp(−h),X], 0<h≤1. In particular when h log T→∞, the fraction of cheap phases in that shell that have no expensive partner is asymptotic to (k−1)log 3 / T. Among unpaired phases the log height in the shell is asymptotically uniform and independent of the simplex shares on the other k−1 primes; the missing coordinate share is exactly log 3/T. For k=2 the exact pairing still holds, but a one-prime residual is discrete on a fixed-width logarithmic shell and the residual simplex/height conclusion does not follow.

The drift multipliers therefore do not generate a generic small difference between two independently shifted lattice counts. Their ratio is exactly a prime step in the same exponent lattice. The leftover facet, not a different interior phase distribution, accounts for the imbalance. This uses both signs being active and the exact entrance book; it is not a count of actual prime configurations.
