# Near-geometric marked subdivisions form a Sierpiński simplex

[Riemann’s rational-period theorem](https://github.com/eliottcassidy2000/math/commit/9455a1399d6d1fdcbb532d51d796da3405ecebe3) tells when the geometric lower bound is hit **exactly** at finite n. The following separates those path lengths that can approach it asymptotically from those that pay a fixed relative penalty at every large mark budget.

Keep k old path lengths L_i>0 with total W, subdividing without losing old marks. Let D_n be the minimum per-lie surcharge over all subdivisions with n pieces (n≥k). Define the carry-free simplex set
```
S_k = { sum_(j≥1) 2^(−j) e_(i_j) : each i_j is one of the k path labels }.
```
It consists of normalized lengths whose binary expansions can partition the infinite digit positions (use either expansion at a dyadic choice). This is the usual Sierpiński gasket in barycentric coordinates for k=3; it obeys S_k = union_i (e_i+S_k)/2. It is compact because the digit tail has uniformly small mass.

**Theorem.** Write λ_i=L_i/W. If λ belongs to S_k, then
```
D_n = [ W/(2^n−1) ] [1+O_λ(2^(−n))].
```
If λ lies outside S_k there is a positive relative penalty even in the limit inferior. More quantitatively, for δ equal to the L1 distance from λ to S_k,
```
2^n D_n/W >= 1/(1−δ/2).
```
In particular every pair of positive path lengths is near-geometric asymptotically, including irrational ratios or rational ratios that never attain equality at finite n. For k≥3 the marked lengths can block even asymptotic near-geometric behavior. Three equal paths give a simple obstruction: the digit of weight 1/2 cannot fit on any of their normalized lengths 1/3. These are abstract adaptive read prices, not constraints on physical prime measurements.

## Converse: the geometric envelope retains a marked digit address

Order the n prices from smallest upward. The [weighted independent-read rule](https://github.com/eliottcassidy2000/math/blob/5717863ad9940dac7288748ee1ca89d3d172b1ab/research/weighted_parity_finite_geometric_subdivision_20261213.md) bounds the next price by D plus the prefix mass, hence bounds the j-th **largest** price by C·2^(−j), where C=2^n D. Assign the first n digits to the actual labels of those pieces and assign every later digit arbitrarily. This gives α in S_k with L_i/C ≤ α_i for each i. The L1 distances from L/C to α and to λ both equal 1−W/C, by coordinatewise domination. Therefore δ≤2(1−W/C). This also gives the potentially stronger lower bound min_(α in S_k) max_i λ_i/α_i for C/W, with positive-over-zero interpreted as infinity.

## Construction: exact old lengths with exponentially small relative slack

Fix an infinite carry-free address for λ. Start with ideal prices w_j=W·2^(−j), j=1,…,n on their prescribed labels. The ideal deficit is D0=W·2^(−n); the missing price for each label is a nonnegative tail δ_i≤D0, with sum D0. These truncated pieces do not quite sum to the old lengths.

Choose a fixed K large enough that every label appears among the first K, largest, pieces. Let S_i be the price assigned to label i among pieces K+1 through n. If an address has positive infinite mass beyond K on its label, S_i is bounded away from zero for all sufficiently large n. If it has zero infinite mass there, S_i=δ_i=0. Thus η=max_(i:S_i>0) δ_i/S_i is O_λ(2^(−n)); an empty maximum is zero. Multiply all prices with j>K by 1+η. On each label remove ηS_i−δ_i≥0 from one of that label’s pieces j≤K. This is possible for large n because corrections tend to zero and the designated large pieces have fixed positive size. The old lengths now hold exactly.

Among the increased small pieces, the deficit is at most (1+η)D0 because they form an initial geometric tail in ascending processing order. In the large region the prefix of smaller mass is never below its original value: it received total extra mass ηΣS_i before any trims, and the sum of all subsequent trims is only ηΣS_i−D0. The large prices did not increase, so no large deficit exceeds D0. Sorting by price can only improve the maximum deficit (adjacent inversion argument). Therefore D_n≤(1+η)D0. The universal lower bound W/(2^n−1) gives the stated relative error.

For two labels, choose complementary binary expansions of λ_1 and 1−λ_1. For three labels the allowed normalized lengths lie on the iterated triangular address set, not the whole simplex. Thus exact Mersenne resonance and asymptotic access are different: integrality controls exact finite attainment; fitting infinite marked dyadic addresses controls the limiting relative price.
