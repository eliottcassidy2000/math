# Above the microscopic cutoff, near balance forgets its spatial address

In the marked (0,1) chart, choose an L-letter repeat/switch word using either fair probabilities or the original carry probabilities. The word determines a depth L+2 marked seam at spatial position Z_L. Let d be its normalized scalar defect. Fix a continuity phase r>0 and condition on a strictly positive defect at odds at most r(2/3)^n. As n→∞ and L−n→∞, **the conditional spatial law of Z_L returns to its original chart law**: uniform on [1/2,1] for fair words, the original restricted carry law for carry sampling. In both cases it is asymptotically independent of the counted final run excess and the named ratio immediately after the penultimate switch.

The last two marks here distinguish [microscopic prefix atoms](https://github.com/eliottcassidy2000/math/blob/083bd031eb976de8335afe3052c6a33f69fe1cfe/research/hardy-omission-carry-weighted-near-balance-phase-profile.md) from the stationary regime. At fixed microscopic cutoff the limit is a finite marked set of dyadic spatial positions, not the original spatial law.

## Joint formula

Write a=3/2. Every sufficiently small strictly positive defect has a unique suffix BA^jB, so d/[6(1−d)]=T a^(−j), where T is the ratio after the first B of that suffix. Put ell=j−n. Let μ be the stationary distribution of the row x before the first B, computed with the sampling rule being used, and put T(x)=v/[4(u+w)].

Let b=1/2 and K(x)=1/4 for fair words, or b=3/4 and K(x)=(13/48)(u+w)/(3u+2v+w) for the carry law. If I is any fixed cylinder of initial marks, and G is any bounded continuous function of T, then
```
b^(−n) E[1{Z_L in I, ell=e, 0<d/[6(1−d)]≤r a^(−n)} G(T)]
  → Pr_chart(I) b^e ∫ 1{T(x)≤r a^e} G(T(x)) K(x) dμ(x).
```
At fixed e the number of letters before the suffix, L−n−e−2, tends to infinity. After prescribing I, the remaining prefix chain starts from its named row and still converges to μ. This is precisely the prefix-forgetting argument in the [carry phase theorem](https://github.com/eliottcassidy2000/math/blob/083bd031eb976de8335afe3052c6a33f69fe1cfe/research/hardy-omission-carry-weighted-near-balance-phase-profile.md) or the [fair phase theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/b263e7d52b3fff56f4decd9bb2c76f199d94b8ff/abstract-concepts/erdos-dyadic-seam-near-balance-log-phase-profile.md). In the fair case the suffix probability is exactly b^j/4. In the carry case it is K(x)b^j plus a uniformly bounded multiple of (1/2)^j, negligible after dividing by b^n. The named ratio bounds make e bounded below and make its upper tail uniformly geometric, so one can sum the formula over all e. The denominator is the positive unconditional scalar phase prefactor. Division shows independence of each initial cylinder and the limiting pair (ell,T); cylinder approximation gives the claim for the real address.

## What changes at exact and microscopic balance

The [geometric exact-balance tube](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md) collapses equally to 0 and 3/2, and [actual mass on the full exact tube](https://github.com/eliottcassidy2000/math/blob/5be83b140fb0e122ea1177d2384c5b33959351dc/research/nemenyi-erdos-balanced-seam-full-tube-carry-mass.md) collapses instead to the ladder distribution. The [marked microscopic addresses](https://github.com/eliottcassidy2000/math/blob/19473fc1866d4464aa425c9a1c7a4c46b085c337/research/weil-erdos-balanced-seam-marked-microscopic-defect-spectrum.md) give a finite spatial distribution at each fixed score bound. In the regime here, arbitrary fixed initial cylinders recover their original masses even though the total passing fraction still has a nonconstant logarithmic phase. These are distinct conditionings in the reference omission host, not statements about unrestricted Erdős problems.
