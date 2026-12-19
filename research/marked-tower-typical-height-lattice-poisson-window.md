# A Poisson lattice window for typical nested tower height

In the [uniform exact-size nested forest model](https://github.com/eliottcassidy2000/math/blob/03461ce56ffe930cc644643268cd4a1df0325752/research/marked-tower-typical-height-square-root-logarithm.md), let t give expected size n, and let mu_h be the exact grand-canonical mean number of [named height-h witnesses](https://github.com/eliottcassidy2000/math/blob/004d6540cbdcd9ec7f0885aada428ecddcb74590/research/gauss-marked-tower-one-tag-spectrum-and-carry-path-count.md), summed over the source types and starting multiplicities. In the bounded-width typical height band:
- If mu_h tends to lambda in (0,infinity), the exact-size witness count tends to Poisson(lambda), and the height has masses exp(-lambda) at h-1 and 1-exp(-lambda) at h in the limit.
- If mu_h tends to zero or infinity, the probability of height at least h tends respectively to zero or one.
- The ratios mu_(h+1)/mu_h tend to zero, so a continuous extreme-value law would be inappropriate. One can use the exact mean without any quantitative rate for the ordered-factorization asymptotic.

## Trimming and the conditioning step

For source weight s and initial multiplicity m, put y=2^(h-1)mts. It is t times the total fixed witness weight. The path probability is
```
(1-e^(-ts)) prod_(j=0)^(h-2)(1-e^(-2^j mts)) exp(-y).
```
Discard witnesses with y>h^3. In the [upper sum for the typical scale](https://github.com/eliottcassidy2000/math/blob/03461ce56ffe930cc644643268cd4a1df0325752/research/marked-tower-typical-height-square-root-logarithm.md), factor out e^(-h^3/2) and use exp(-y/2) instead of exp(-y), giving a discarded mean at most exp(-h^3/2+O(h²)). The uniform local envelope transfers this negligible error to fixed total size.

For any fixed k disjoint trimmed witnesses, O(kh) named geometric variables are fixed and their combined required weight is O(kh³/t). Removing them changes the mean by O(kh/t) and the variance by O(kh/t²): for each weight s, both bounds follow directly from the geometric mean and variance with parameter exp(-ts). Thus the residual target differs from its mean by o(sigma), and the residual variance is asymptotic to sigma², with sigma of order t^(-1-rho/2). The same local Fourier proof yields
```
Pr(T=n | the k specified witnesses) / Pr(T=n) = 1+o(1)
```
uniformly in these choices. The small-arc expansion is uniform because the deleted variables only decrease the positive third-cumulant bound; the large-arc bound tolerates O(kh) deleted colors. Hence joint disjoint witness probabilities transfer with relative error o(1).

## No factorial-moment loss from intersecting witnesses

Distinct paths of fixed height h cannot coexist if they intersect. For a fixed path, sources of intersecting alternatives occur among the first h ancestors of one of its h vertices, giving at most h² possible sources. Uniformly over one source, the summed probability of all of its length-h witness choices is at most
```
exp(-(log 2)h²/2 + O(h log h)).
```
To see this, bound the parked factors at each multiplicity by (y')^(h-1)2^((h-1)(h-2)/2)exp(-(2^(h-1)-1)y') with y'=mts, maximize over y'>0, and sum the original geometric source probabilities (at most one). Thus the sum of product probabilities of overlapping pairs is o(mu_h). When mu_h has a finite positive limit, deleting these overlaps from every fixed factorial moment changes it by o(1). The retained configurations are disjoint, so their probabilities factor before conditioning and transfer by the previous lemma. This proves the Poisson limit. For mu_h diverging, the two disjoint moments instead give concentration; for mu_h vanishing, Markov suffices. The diagonal terms are negligible in the diverging case by division by mu_h².

## Steepness of the lattice step

Extending a witness by one parked type multiplies its probability by (1-e^(-y))e^(-y). For a small fixed c>0, the fraction of the height-h mean from y<=ch tends to zero. In the upper bound on the witness sum, replace y^h e^(-y) there by (ch)^h and apply the summatory source estimate up to the cutoff; this gives a factor (ch)^(h+rho) in place of the gamma bound. Relative to the matching lower bound in the typical-scale proof, taking c sufficiently small saves exp(-C h). On y>ch the extension multiplier is at most exp(-ch). The consecutive-mean ratio therefore vanishes uniformly in the band. At a finite positive critical mean the next level vanishes and the previous one diverges, giving precisely the stated two-height limit. This is a law for this marked centerless class, not for arbitrary finite automorphism towers.
