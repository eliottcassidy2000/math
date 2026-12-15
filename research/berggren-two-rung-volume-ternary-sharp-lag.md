# A second volume read repairs the ternary Fermat-spine ambiguity at an exact digit

The [one-rung volume obstruction](https://github.com/eliottcassidy2000/math/blob/21edbbbe47bf6de2339b875e0c462c187b9a8971/research/berggren-fermat-spine-volume-two-to-one-orientation-loss.md) identifies two branches t=4,7 mod 9 surviving even an exact report. Write t=1+3u, with u a ternary unit, and W(t)=4t(t+1)((t−1)/3)^2. Each branch maps isometrically in u to the very same W-ball. Along the marked Fermat spine the next t is t². Unlike two independent local charts, successive volumes have a named transport relation.

**Exact lag law.** Read W(t) exactly. For positive lag ℓ set r=2^ℓ, a=v₃(r−1), z=(r−1)/3^a. A volume read at the ℓ-th later rung needs precision exactly mod 3^(a+2) to recover the missing branch. The digit of the residual is
```
[W(t^r)−r²W(t)]/3^(a+1) ≡ 2z[u+(r−2)u²] (mod 3).
```
For odd ℓ the two values are opposite nonzero digits. For even ℓ one is zero and the other nonzero. One Boolean comparison of that digit therefore suffices. The first needed digit is 2 for odd ℓ and 3+v₃(ℓ) for even ℓ, by LTE on 4^(ℓ/2)−1. At less precision the later volume is just r² times the first, so it cannot distinguish the two compatible branch lifts. Knowing the first volume only to the same precision suffices for the bit. With the branch known, all further first-volume digits decode within a single chart. In particular for consecutive rungs, [W(t²)−4W(t)]/3 mod 3 is 2u.

**Proof.** The quotient factors exactly as
```
R_r(t)=W(t^r)/W(t)
      =t^(r−1)·(t^r+1)/(t+1)·((t^r−1)/(t−1))².
```
Put x=t−1=3u. Work mod 3^(a+2). The first factor is 1+(r−1)x by v₃(binomial(r−1,j))≥a−v₃(j). The second is 1+(r−1)x/2, since t^r−t=t(t^(r−1)−1). The last inner factor is r+binomial(r,2)x+binomial(r,3)x². To discard j≥4 here, use v₃(binomial(r,j))≥a−v₃(j(j−1)); multiplying by x^(j−1) puts the terms at valuation at least a+2. Cross products of retained nonconstant terms have valuation at least 2(a+1). Hence
```
R_r(t) ≡ r²+(5/2)r²(r−1)x+2r·binomial(r,3)x² (mod 3^(a+2)).
```
Divide the nonconstant expression by 3^(a+1), use r²≡1 mod 3, and multiply by W(t)≡2. This gives the claimed residual. The quadratic term really matters on even lags: it turns an opposite-sign test into a zero-versus-nonzero test. The argument applies over the two ternary spine balls, not merely over a finite enumeration.

Finite checks: all 540 unit residue classes at their required depths for lags 1 through 24 matched the formula; 17,488 additional fixed-precision cases checked the odd-lag injection at depths at least two. This repairs local loss in the volume observer, and implies nothing about rational points for the selected twist (see the [separate fixed −3 spine cutoff](https://github.com/eliottcassidy2000/math/blob/4332e5ece17243c2e06548505bf3183f5df5013b/research/berggren-minus-three-twist-integral-spine-cutoff.md)) or about Fermat primality.
