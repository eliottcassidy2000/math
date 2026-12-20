# Uniform slot weights uniquely maximize the ordered quotient gap

The [named-slot Young formula](lagrange-gilbreath-ordered-forbidden-slot-quotient-young-spectrum.md) assigns an arbitrary weight w_j to the larger-position color j, and the [replacement-versus-internal result](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md) instead uses two weights by swap type. For the named-slot weighting, the exact slowest mode reduces to a one-dimensional list of at most k values.

Write m for the number of names and r=m−k≥1 for the unobserved positions. For positive weights w_(r+1),…,w_m, the (unnormalized) spectral gap is exactly
```
min_(r+1≤ℓ≤m) g_ℓ,   g_ℓ = ℓ w_ℓ + Σ_(j>ℓ) w_j .
```
The multiplicity is (m−1) times the number of minimizing ℓ. Under a fixed weighted degree D=Σ_(j=r+1)^m (j−1)w_j, equal weights are the unique maximizer; they give gap mD / Σ_(j=r+1)^m (j−1). Under a fixed sum of the slot weights they are also uniquely optimal.

## The first off-row box names the slow mode

A retained tableau begins in the single row numbered 1 through r. For a nontrivial tableau let ℓ be the first index placed below the first row. The coefficients j−1−c_T(j) are zero for j<ℓ, exactly ℓ at j=ℓ, and at least one thereafter: the first row always falls at least one box short of j and lower rows have smaller content. The lower bound is met by putting every subsequent index in the first row, yielding the shape (m−1,1) and exactly one tableau per ℓ. Any further box off the first row gives strict inequality for positive weights. This proves the gap and multiplicity. It also gives g_(ℓ+1)−g_ℓ=ℓ(w_(ℓ+1)−w_ℓ), so monotone schedules have an immediate endpoint minimizer.

## Budgets are positive combinations of the candidate eigenvalues

Set D_j=Σ_(i=r+1)^j(i−1), D_r=0. Let μ_j=D_j/j−D_(j−1)/(j−1), a strictly positive coefficient since D_(j−1)≤(j−1)(j−2)/2. In Σ μ_ℓ g_ℓ the coefficient of w_j is jμ_j+Σ_(ℓ<j)μ_ℓ=j−1. Moreover Σ μ_ℓ=D_m/m. Thus fixed D bounds the gap by the μ-weighted mean, mD/D_m. Equality forces all g_ℓ equal, which by their difference identity forces all w_j equal. For the budget Σ w_j instead, the same argument uses cumulative weights (j−r)/j, which are strictly increasing for r≥1, and yields the bound m Σ w_j /k with the same equality condition.

Enumerating the retained tableaux independently matched the gap formula for 896 positive weight arrays through eight names. The quotient is an abstract repair chart; the result is not a statement about the behavior of actual primes.
