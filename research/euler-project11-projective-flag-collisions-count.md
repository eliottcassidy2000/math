# Quantifying what a projective return census forgets

Use the [all-rank independent flag realization](https://github.com/eliottcassidy2000/math/blob/d86c9f16c5cfc07f32b037d457fd71cbc7a4d637/research/project11-all-rank-prescribed-projective-coordinate-flags.md). In rank r and slope e put D_i=e(i−1), 1≤i≤r−1. At sufficiently large phase the full projective period is fixed, and each deadline vector k in ∏_i[0,D_i] determines a realizable named profile: coordinate i passes iff the multiplier valuation t≥k_i.

For 0≤j≤e(r−2), the number of distinct named flags with **exactly the same maximal-loss density** 1/(r p^j) is therefore
```
N_j = ∏_i (1+min(j,D_i)) − ∏_i (1+min(j−1,D_i)),
```
where the second product is zero for j=0. This counts flags rather than companions, so changing coefficients without changing their deadline is not overcounted.

One can also retain the entire anonymous pass count as a function of t, not merely the final density. It determines the unordered multiset of deadlines, since its increments give their multiplicities. Write that multiset in decreasing order b_1,…,b_(r−1). The number of distinct named flags producing this **same full anonymous census** is
```
[ ∏_j ( #{i:D_i≥b_j} − j + 1 ) ] / ∏_u m_u!,
```
where m_u is the multiplicity of deadline u; an impossible multiset gives zero. To prove it, place deadlines from largest to smallest. The eligible positions form nested sets, and all j−1 positions already used are eligible for the next deadline, so exactly the stated number remain. This counts labeled occurrences; divide by the factorials of equal values.

For example with slope one and rank 2m+1, assign deadlines 0 to coordinates 1 through m, and assign 1,…,m to the remaining m coordinates in any order. Each of the m! flags is legal, has the same projective period, the same final density, and the same pass-count function at *every* multiplier valuation. Nevertheless they disagree on named coordinates. Thus even an exact anonymous timetable can hide factorially many ordered patterns in ordinary companions. No geometric Frobenius or Witt realization is inferred.
