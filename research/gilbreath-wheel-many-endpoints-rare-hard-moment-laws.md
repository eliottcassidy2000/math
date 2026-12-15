# Many endpoints on one wheel: a different scale from the mean

Let Z be the [limiting three-flip fraction](https://github.com/eliottcassidy2000/math/blob/0745943182427e2cd807a3f929951a99707246f1/research/gilbreath-three-flip-density-discrete-limit-law.md) and let C≈1.06068 be the positive constant in the [sharp left-tail law](https://github.com/eliottcassidy2000/math/blob/e96c0069edb91f94a2a6865dce329fdf5fe5f0ef/research/gilbreath-wheel-three-flip-double-exponential-left-tail.md). The same law has two operational consequences:
```
(E[Z^(−m)])^(1/m) ~ sqrt(log m)/C,
−log E[(1−Z)^m] ~ C m / sqrt(log m).
```
The second expectation is the limiting probability that **all m independent uniform endpoints on the same randomly chosen wheel** need four flips. Sampling the wheel afresh for each endpoint instead gives the ordinary exponential (1−E Z)^m. This comparison takes the wheel cutoff to infinity first, with m fixed, then sends m to infinity.

To prove the second formula, put u=(C−ε)/sqrt(log m) and v=(C+ε)/sqrt(log m), with 0<ε<C. The tail law gives Pr(Z≤u)≤exp(−m^(1+δ)) and Pr(Z≤v)≥exp(−m^(1−δ)) for some δ>0 depending on ε and all large m. Split the upper expectation according to Z≤u, and bound the other part by exp(−mu). For a lower bound restrict to Z≤v, where the integrand is at least (1−v)^m. Since mv²=o(m/sqrt(log m)), these squeeze the result as ε→0. The same estimates show Z sqrt(log m)→C in probability under the tilted law with weight (1−Z)^m. In fact on the upper side Z≥v the weight alone is ≤exp(−mv), while the denominator has the stated asymptotic; on the lower side use the double-exponential bound. So the all-failure experiment selects the rare hard wheels objectively, rather than merely lowering their mean score.

For the first formula write W=1/Z. For any ε in (0,C), its tail for large w lies between exp(−exp((C+ε)²w²)) and exp(−exp((C−ε)²w²)). A lower bound follows from the event W≥sqrt((1−δ)log m)/(C+ε): its probability is at least exp(−m^(1−δ)), whose m-th root tends to one. For the upper bound let w₀=sqrt((1+δ)log m)/(C−ε) and divide W≥w₀ into the dyadic bands [2^l w₀,2^(l+1)w₀). Their moment contribution divided by w₀^m is at most the sum over l≥0 of
```
exp[m(l+1)log 2 − m^((1+δ)4^l)].
```
That sum tends to zero, since the negative exponent already dominates m when l=0 and grows faster than geometrically thereafter. Below w₀ the moment is at most w₀^m. Let ε,δ decrease to zero. All quantities concern sign edits on full residue wheels, not primality or actual prime gaps.
