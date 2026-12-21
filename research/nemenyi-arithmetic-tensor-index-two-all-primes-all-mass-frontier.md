# Two almost-complete half-systems exclude every larger support

Let p≥19 be prime, and let a half-system of frequencies contain exactly one member of each {k,−k} among the nonzero characters of C_p. Delete one frequency from it. For any integral mass m≥3, **every measure on at least three occupied sites has higher leakage on this marked half-system than every one-outlier measure**. The bound holds separately for each half-system, regardless of the deleted marker.

Consequently for two doubling orbits of odd order (p−1)/2, deleting one mark per orbit yields *no* extra deterministic Pareto points at any integer mass. The entire frontier consists of the same one-outlier distances as at mass two for those markers. In particular [the linear 1:2 frontier](./cauchy-arithmetic-tensor-index-two-exact-leakage-frontier.md) and [the placement optimum](./riemann-arithmetic-tensor-doubling-maximal-two-orbit-frontier.md) apply across all integral masses. For m≥11, [Euclid's exposed-frontier result](./euclid-arithmetic-tensor-one-outlier-orbit-frontier-curvature.md) is therefore global, not merely conditional on a two-site ansatz. The only smaller nontrivial prime with doubling order odd and equal to (p−1)/2 is 7 (direct trial on 3, 5, 7, 11, 13, 17); for the 1:2 marking see [the separate seven-clock proof](./nemenyi-arithmetic-tensor-seven-clock-all-mass-orbit-frontier.md). This does not apply to the separate three-orbit Fano marking.

## Proof via Jensen across all the retained characters

For any nonzero distance d, the sum of 1−Re χ(d) over an entire half-system is p/2, by summing the geometric progression and pairing opposite frequencies. A deleted term costs at most 2. For normalized squared Fourier modulus tχ=|μ̂(χ)|² and cross-mass sum P=Σ_(a<b)n_a n_b, the identity for 1−tχ therefore implies
```
sum_(retained χ) (1−tχ) ≥ (2P/m²) (p/2−2).
```
At least three occupied sites give P≥2m−3. On the s=(p−3)/2 retained frequencies, Jensen for −log gives the lower bound
```
leakage ≥ −(p−3)/4 · log[1−(2(2m−3)/m²)·(p−4)/(p−3)].
```
A vanishing Fourier coefficient already gives infinite cost. For comparison, the entire half-system (even *before* deleting a mark) costs an outlier
```
H_m = (p/2) log(m/(m−1)) − (1/2)log(1+(m−1)^(-p)).
```
This is independent of d≠0: pair opposite roots in ∏_(k=0)^(p−1)(m−1+ζ^k)=(m−1)^p+1. Every deleted-mark outlier costs at most H_m.

After dividing by p/2, the Jensen lower bound increases with p. For m=3,4,5 it already exceeds log(m/(m−1)) at p=19: the expression inside the log is, respectively, 3/8, 53/128, and 19/40, and the respective exact checks are (denominator/numerator)^8>(m/(m−1))^19. For m≥6 even the weaker linear estimate is enough. It suffices to show
```
(p−4)/p > [m²/(2m−3)] log(m/(m−1)).
```
By integrating 1/(1+x)≤1−x/(1+a) on [0,a], the right side is ≤m(2m−1)/[2(m−1)(2m−3)]. Both factors m/(m−1) and (2m−1)/(2(2m−3)) decrease, so at m≥6 it is at most 11/15<15/19. This proves the strict comparison for every p≥19.

Any two-site measure with more balanced masses is coefficientwise worse than the outlier at that distance. For outliers, each marked cost is H_m minus the cost of the deleted character alone. On absolute frequency-times-distance in [1,(p−1)/2], the deleted-character cost is strictly increasing for every m≥2. Thus the partial order on the marked costs depends on the absolute modular distances only, not the mass. In the 1:2 placement this gives distances (p+1)/4 through (p−1)/2, with no unspecified full-support competitors.

Integer endpoint audit:
```js
for (const [m,a,b] of [[3n,3n,8n],[4n,53n,128n],[5n,19n,40n]])
  if (b**8n*(m-1n)**19n <= a**8n*m**19n) throw Error("Jensen endpoint");
```

This is a result about all integral measures in the formal norm-register model. It does not imply that the marked Fourier comparisons occur in actual prime or Gilbreath data.
