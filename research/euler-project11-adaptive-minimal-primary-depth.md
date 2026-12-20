# Adaptive primary jets stop at the exact nilpotence depth

In [the finite primary jet bank](https://github.com/eliottcassidy2000/math/blob/cb714ac8bb7c4dbc26df903f1cc22c8d358a75ba/research/project11-finite-primary-jet-bank-reconstructs-link.md), work at one marked closed point with parameter F, in the finite local ring S/(F^(dr)), and let I be the primary Fitting ideal of the primitive link there. The universal cutoff dr can be replaced by the actual least q with F^q∈I. Denote it by q*. It is the nilpotence index of the marked parameter on the quotient S/I at that point.

More importantly the stopping test uses a single extra marked layer, which need not be retained once it certifies the cutoff. At depth q, the observed ideal is (I+(F^q))/(F^q). To test whether F^(q−1) already vanishes, check whether it lies in that observed ideal. If it does, F^(q−1)=i+F^q a implies F^(q−1)(1−Fa)=i. The parenthesized term is a unit at the marked point, so F^(q−1) belongs to I. Conversely membership in I obviously implies the observed membership. To test whether F^q belongs to I, one therefore needs depth q+1; once found, the preceding jet already determines the full ideal by inverse image. The one extra depth confirms the stopping certificate. The universal bound dr supplies a known stopping certificate at the last possible depth, so no observation beyond dr is needed.

There are examples filling the gap between residue multiplicity and the universal cost. At the linear point z=T−1 take h=z^r−p^e with 1≤e≤d. Then the quotient is free on 1,z,…,z^(r−1) over Z/p^d, with z^r=p^e. Consequently

    q* = r ceil(d/e).

The parameter z^(q*−1)=p^[e(ceil(d/e)−1)] z^(r−1) is still nonzero. If q*−1>r, replacing h by h+z^(q*−1) preserves the residue multiplicity r and all observations at depths q<q*, while it changes the integral ideal. In this range the adaptive stopping index is sharp even with the initial residue read supplied. At the other end, e=d gives the monomial ideal with cutoff r; no claim of sharpness below its known residue length is needed.

This is an ordinary Fitting-ideal comparison at a named center, not higher Witt gluing.
