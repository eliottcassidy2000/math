# The upper-wheel trim profile, including its second-order constant

Let B_e(r) count vetoed folded displacements, including zero, in the upper selector wheel, and write x=2e/r. The [exact remainder rule](https://github.com/eliottcassidy2000/math/commit/84a914b58f3da5be5ff6363929463968e0660a08) gives, uniformly throughout its upper-wheel range (the formula also defines a formal profile for 0≤x<1),
```
B_e(r) = r F(x) + O(sqrt(r)),
F(x) = Σ_(q≥2 even) min(1/[q(q+1)], x/q)
     + Σ_(q≥3 odd) max(0,min(1/[q(q+1)],(qx−1)/[q(q−1)])).
```
This computes the macroscopic profile at fixed x, not only its logarithmic part as x→0. In particular F saturates at 1/2 exactly at x=2/3. At sublinear trims it gives a sharper pointwise expansion than the [leading term](https://github.com/eliottcassidy2000/math/commit/3a65117a93532a777fe5005f86787fa12be27e1e):
```
B_e(r) = e [log(r/e)+γ+1−log 2] + O(e²/r + sqrt(r)).
```
It identifies the constant term to o(e) for sqrt(r)≪e≪r. These are local-wheel conclusions, not consecutive-prime claims.

## Slice by quotient, not by the divisor name

For t>0 put q=floor(r/t) and s=r−qt. The quotient slice is r/(q+1)<t≤r/q. For even q veto means s≤2e, giving t≥(r−2e)/q. For odd q veto means t+s≤2e, giving t≥(r−2e)/(q−1) if q≥3. The q=0 and q=1 slices are not vetoed because 2e<r. Thus veto locations already lie below r/2, inside the folded displacement range. The lengths of these subintervals divided by r are exactly the summands in F. For q up to sqrt(r), replacing integer counts by lengths costs O(1) per interval. All larger q fit inside t≤sqrt(r), and both their length and their integer count are O(sqrt(r)). Zero adds just one. For x≥2/3 every q≥2 slice is full; otherwise q=2 still has an open unvetoed portion. Thus for integer e with 2e/r≥2/3 the exact count is floor(r/2)+1.

## The two parity contributions at small x

Even q saturates at q+1≥1/x. The unsaturated sum uses even reciprocals up to 1/x, giving x/2·[log(1/(2x))+γ]+O(x²); the saturated tail is x/2+O(x²). For odd q the active unsaturated zone is 1/x<q<2/x−1. There
```
(qx−1)/[q(q−1)] = x/q−1/q²+O(x/q²+q⁻³).
```
The odd harmonics contribute (x/2)log 2+O(x²), while the odd reciprocal squares subtract x/4+O(x²). The saturated odd tail adds x/4+O(x²), canceling the subtraction. Moving endpoints by a bounded number of indices affects each estimate only by O(x²). Therefore
```
F(x) = (x/2)[log(1/x)+γ+1] + O(x²),
```
which proves the claimed e-scale constant. The identity of the two x/4 contributions explains why the odd slice matters even though it supplies none of the x log(1/x) term. For example r=1,000,000 and e=130,000 give 361,669 exact remainder-rule vetoes including zero; the continuous profile gives approximately 361,666.67, while retaining only the small-x expansion already gives 380,157.61.
