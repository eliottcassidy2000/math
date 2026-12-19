# All Gaussian pair laws and all winning quotas still do not identify the height

[Euler's three-column example](./absolute-shtuka-gaussian-pair-extension-obstruction-three-tournament.md) uses the same Gaussian pair laws but different winning quotas. Here the quotas agree too. Two exchangeable triples have **identical independent-standard-Gaussian pair laws and identical marked winning probabilities (1/3,1/3,1/3)**, yet their expected maxima differ by an explicit strictly positive constant. Thus even adding the full gradient at the marked zero shift does not recover the scalar rank-one height from pair readings.

## A sign register invisible to every pair

Take H₁,H₂,H₃ independent half-normal random variables, each distributed as the absolute value of a standard Gaussian. Independently choose a uniform sign triple with product +1, and set X_i=sign_i H_i. A second law uses a uniform sign triple with product −1 and the same magnitude distribution. Each pair of signs is independent uniform, and each magnitude pair is independent, so every pair (X_i,X_j) is independent standard Gaussian in both models. Both triples are exchangeable and have no ties. Therefore the probability of being the maximizing coordinate is exactly 1/3 at every named coordinate. As in the [greedy rank-one coarea comparison](./absolute-shtuka-height-shift-rank-coarea-tournament-gradient.md), these are the derivatives of expected maximum with respect to the three shifts at zero.

## Exact nonzero height difference

Write a,b,c for the expected minimum, median, maximum of the three magnitudes; let h=EH_i and d=E max(H₁,H₂). Under sign product +1, one scenario has all signs positive and three have exactly one positive sign. Under product −1, one scenario has all negative signs and three have two positive signs. Thus
```
E max X_+ = (c+3h)/4,
E max X_− = (−a+3d)/4.
```
Now 3h=a+b+c and 3d=2c+b (drop a uniformly random one of the three magnitudes). Therefore
```
E max X_+ − E max X_− = a/2
 = (1/2)∫_0^∞ [2(1−Φ(t))]^3 dt >0.
```
The independent triple is the equal mixture of these two laws, so their heights are displaced from the independent value by ±a/4. The excess cannot be attributed to unequal marked quotas, to pairwise dependence, or to ties.

One convenient way to see why the hidden register matters is the identity range = half the sum of pairwise absolute differences for any three real numbers. The pair laws fix the expected range. Global sign negation interchanges the two laws and sends maximum to minus minimum. Hence the height difference must live in the midrange, not the range; the sign-product bit prices precisely that asymmetric information.

The [single-pair Gaussian entropy profile](./absolute-shtuka-source-gaussian-pair-exact-height-profile.md) remains exact for each pair here, and so does its fair ordering at zero shift. The obstruction only appears on the triple. The [optimized transport gap](./absolute-shtuka-source-height-optimal-transport-conditioned-matching.md) is a separate example of two pieces of information that marginals do not retain. This comparison tests inference from the pair clauses plus marked quotas alone; it does not claim both triples satisfy other source axioms or that higher joint Gaussian laws fail in a setting where they are given.
