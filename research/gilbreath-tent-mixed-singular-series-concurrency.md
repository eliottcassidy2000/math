# Two tent weights need a shared concurrency ledger

Extend the [single-weight mean](https://github.com/eliottcassidy2000/math/blob/45725f6cd1d38cdb5c58c6128ffff9ab9ca49e10/research/gilbreath-tent-mean-singular-series-line-arrangements.md). For two fixed positive translations and fixed half-gap shapes, evaluate their singular series on the **same** scale progression. The mixed mean has an Euler product. Its prime factor, divided by the product of the two local means, records which concurrency addresses are shared. Separate concurrency totals do not suffice.

For tuples of sizes k,l, put d_A(s)=k−ν_A(s), d_B(s)=l−ν_B(s) on the rational scale line, where ν is the number of distinct offsets at the specified rational s. These are finitely supported. Write D_A=Σd_A, D_B=Σd_B and C=Σ d_A(s)d_B(s). Away from the finite exceptional set where the rational incidence pattern changes or the scale is frozen, CRT averaging over prime q gives the normalized-denominator numerator of the mixed Euler factor as

    (1−k/q)(1−l/q)
    + [(1−k/q)D_B+(1−l/q)D_A]/q²
    + C/q³.

Indeed the local numerator for either tuple is 1−k/q+d_A(s)/q, and each rational address has measure 1/q in the generic scale clock. Subtracting the product of the two local mean numerators gives **C/q³−D_A D_B/q⁴**. Thus generic local covariance is positive for all sufficiently large q whenever the profiles share an address, but it is strictly negative if the nonempty profiles have disjoint addresses. This is a local comparison; exceptional factors can change the sign of a global comparison.

The average of the mixed weights over a scale progression equals the product of the local mixed means. For a finite prime cutoff this is CRT. The tail-log average for the product is bounded by adding the two single-weight tail-log bounds, so it tends to zero in measure. The mixed weights and their finite truncations have uniformly bounded second moments by Cauchy–Schwarz using the fourth moments of the single weights. Those fourth moments use the identical argument as the second moments in the linked proof: fixed powers of n/φ(n) have bounded averages, then apply Hölder to the finitely many pair differences, each constant or injective into an interval of size O(N). The zero local factors are already captured at any cutoff containing all primes ≤max(k,l). Uniform integrability then gives convergence in mean. This concerns arithmetic weights, not an asymptotic for actual prime packets. Compare [Kuperberg's study of sums of singular series](https://academic.oup.com/qjmath/article-abstract/74/4/1457/7226265), where averaging likewise precedes prime-count consequences.

## The five archived template shapes, at common translation one

In the order 87,155,1639,9558,12700, the exact matrix C is
```
263 168 146 224 148
168 259  78 210 120
146  78 523 130 276
224 210 130 537 172
148 120 276 172 499
```
For example 87 and 155 have D=79 and 77, but their cross term is 168. Among the mod-seven shapes, 1639 and 12700 share much more collision weight (276) than 1639 and 9558 (130). Changing the translation on one side scales its rational addresses; the total D stays constant but C need not. Algebraically the matrix is a Gram matrix of the named whole-address deficits, not of pairwise collisions counted with multiplicity.

Exact replay: for each template take its cumulative sums B_i. For each i<j with B_i≠B_j, insert the reduced address s=(i−j)/(B_j−B_i). At that address compute the number of distinct reduced rationals i+B_i s over the entire template and subtract it from the tuple size. Finally take the ordinary dot product of those sparse address dictionaries. The five gap rows are explicitly listed in the linked single-weight replay.
