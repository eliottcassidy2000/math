# A fully covered first-rung improvement needs at least six high-to-high cross reads

This sharpens [Euler's mesoscopic mixed-core obstruction](https://github.com/eliottcassidy2000/math/blob/418a04cb5af90e690ec693c904e7da6710281154/research/gilbreath-first-rung-covered-mixed-core-obstruction.md). At demand 2s−1 on two even shores of size s, a fully cross-covered bank with s+t crosses and t<s cannot beat the [exact minimum-cross cost](https://github.com/eliottcassidy2000/math/blob/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e) if its high-to-high cross core has at most **five edges**. A bank also cannot improve if the shore supporting positive leaf omissions has only one cross-high vertex, regardless of its core size.

The refinement is a charge on **which** high vertices touch both a leaf omission and a high-to-high read. It rules out star forests at every possible fully covered excess, not just the earlier [sharp band through half-excess](https://github.com/eliottcassidy2000/math/blob/3f783a23e49ba757e20ebcb384ae1794682ec1f4/research/gilbreath-first-rung-covered-shores-sharp-to-half.md).

## Retain the active-center incidences

Name A so that its cross leaves have internal omission degree zero; such a shore exists by the mixed two-site test. A vertex is high if its cross degree c is at least two. Let a,b count the high vertices in A,B, and H count the high-to-high cross edges. Write d=c−2 on the high vertices, and L_A=t−a, L_B=t−b for the sums of d on the respective shores. Counting high-to-high and leaf edges gives
```
a+b=s−t+H.
```
A high vertex in A is active if one of its B leaves has a positive omission. Let r be the active count, m=a−r, Q the number of high-to-high edges incident to active A vertices. Let E count high vertices with no leaves and omission degree u=d+1; split as E_A+E_B. Such vertices are the only leafless vertices allowed to spend above d. By Euler's incidence veto two such vertices cannot be adjacent across the seam; each owns at least two distinct high-to-high edges, hence E≤floor(H/2).

A high vertex on B has u≤d unless it is counted in E_B, because A leaves have u=0. Thus B high vertices contribute at most L_B+E_B omitted degrees. The only B leaves able to contribute are leaves of active A centers. Their count is at most
```
Σ_active(d+2) − Q.
```
This subtracts actual cross reads landing on B high vertices, rather than counting them as if they were leaves. Every inactive high vertex in A has u≤d unless counted in E_A. Therefore, with D the total internal omissions,
```
2D ≤ 2t−a−b+2r + Σ_active u + E − Q.
```
Since omissions in A join high vertices only, Σ_active u≤r(a−1). Since an active center must make room for its positive leaf, u≤d−1 there, and Σ_active u≤t−a−r as well. These yield the paired bounds
```
2(D−t) ≤ a²−b+E−Q,
2(D−t) ≤ s−2a−2b+H+E−m−Q.
```
They preserve the named location of the cross incidence and are compatible with the earlier aggregate bounds.

## Exclusions

Let R be the largest integer with R(R+1)≤s, and M be the minimum-cross saving. The two endpoint candidates for the exact formula give M≥binom(R,2) and M≥s/2−R−1, with integer R,s/2.

If b=1, E=0. Indeed the sole B high has A leaves (these exist since t<s) and any high A without a leaf would have only the one possible cross neighbor, contradicting c≥2. Also H−Q≤m because each inactive high A has at most one B high neighbor. If a<R use the first bound to get D−t≤binom(R,2); if a≥R use the second to get D−t≤s/2−R−1. This handles b=1 without any hypothesis on H.

For b≥2 and H≤3, E≤1. If a<R the first bound again gives D−t≤binom(R,2). If a≥R and H=0 the second is enough. Otherwise m+Q≥1 (with no inactive vertices all H edges are counted in Q), so H+E−m−Q≤3. Integrality now gives D−t≤s/2−a−b+1≤s/2−R−1. Both comparisons imply D−t≤M, the claim.

As a sharp direction for further search, the same inequalities imply that if an improving bank has a<R, then H≥2(R+1+b); if a≥R, it requires H+floor(H/2)≥2(a−R+b)+1. These are one-sided filters, not constructions or a complete solution of the remaining first-rung window.

## The four- and five-edge boundary

Suppose H is four or five. If a<R, the first bound still gives D−t≤M (b≥2 and E≤2). If a+b≥R+4, the second bound gives D−t≤M since its correction floor((H+E−m−Q)/2) is at most three. If a+b=R+3, we have b≤3 and m+Q≥ceil(H/b)≥2: each inactive A center can supply at most b high-high edges. The correction is then at most two, again insufficient. The only case left is a=R,b=2. A strict improvement now requires H+E−m−Q≥4 and 2(D−t)≥s−2R.

* **H=4:** capacity H−Q≤2m forces m=2,Q=0,E=2. The two inactive centers share both B high neighbors. At least one B high has an A leaf, so both exceptions cannot be on B. An A exception and B exception would be adjacent, forbidden. Thus both inactive A vertices are exceptional and have u=1. The active omission-degree sum is consequently at most (R−2)(R−3)+2, by counting internal omissions within the active set and its incident omissions to the inactive set. But the exact active-center inequality before relaxation requires Σ_active u≥s−3R+4. This contradicts s≥R(R+1).
* **H=5:** the same capacity yields E=2 and either m=2,Q=1 or m=3,Q=0. In the first case the two inactive centers again touch both B high vertices; both exceptions must be there as above. The active budget is at most (R−2)(R−3)+2 but has to be at least s−3R+5. In the second case the inactive cross degrees in the high core are 2,2,1, and only the first two can be exceptions on A. They touch both B high vertices; as before, the two exceptions must be precisely these two. For the third inactive A vertex let d_0=c−2. The remaining excess available to the active centers gives Σ_active u≤t−a−r−d_0=s−3R+6−d_0, while improvement demands at least s−3R+6. Hence d_0=0, and this nonexceptional vertex has u=0. The active omission-degree sum is then at most (R−3)(R−4)+2, another contradiction.

Thus a fully covered improving bank in this regime needs at least six high-to-high reads, as well as at least two high vertices on the shore that may carry positive leaf omissions.

## Independent archive parallels

- [Rule 30's two observable forks](https://github.com/eliottcassidy2000/math/commit/440f5d123737a1612ed2c37b14e3cdef1ae7e895) separate continuation counts from the particular branch that carries a new word. Here the number of high-high reads similarly misses which branch consumes a potential leaf.
- [Trivalent group seam trades](https://github.com/eliottcassidy2000/math/commit/02f908ca98dbc091b191da3be82d502e14ff8a34) retain the names of the three ports rather than just summed distributions. The charge Q is the corresponding location-sensitive datum in a different graph model.
- [Marked Moore junction capacity](https://github.com/eliottcassidy2000/math/commit/22724110cce61b1b7efb72d14b72eb7e8fa88dc7) excludes a cheap option by accounting for which branch already spends the junction. Here every active-center high-to-high incidence spends one slot that could have been a positive leaf.

This is a finite pair-read obstruction. It does not establish a prime-gap inequality or the leading Gilbreath column.
