# Sharp active-witness cost of shielding a private-tip grid

Extend the [economical exterior shield](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32) and the [marked high-codegree grid](https://github.com/eliottcassidy2000/math/commit/7d5ea6c1ff87923e3b5db4646de1e3ec9fb6dc7d). The grid has h row vertices, b column vertices, and one private triangle tip for every row–column edge. Require every missing internal pair to have at least κ exterior common neighbors, but leave every old edge in exactly one triangle. Count **active shield vertices**, exterior vertices adjacent to at least two grid sites; do not count the satellite vertices that support their spokes.

Let W_κ(s) be the smallest N admitting s subsets of [N] with every directed set difference of distinct members of size at least κ. Then the optimal number of active shield vertices is between
```
W_κ(h)+W_κ(b)    and    W_κ(h)+W_κ(b)+3κ.
```
For κ=1, W_1(s) is the inverse central-binomial bound. For any fixed κ≥1 and s→∞,
```
W_κ(s)=log_2 s + (κ−1/2) log_2 log_2 s + O_κ(1).
```
Thus the row and column address costs are additive, and multiplicity increases the logarithmic correction, not the coefficient of the main log. This is about active common witnesses, not the smaller-order question of how many page-supporting satellites can be shared.

**From grids to codes.** For each row i record the set A_i of active vertices adjacent to it. One such vertex cannot also touch a column (the old row–column edge already has a page). Any exterior vertex seeing the tip in cell (i,j) must avoid row i for the same reason on the tip's old arm. But for i'≠i it must be possible to find at least κ common neighbors of row i' and that tip. Therefore |A_(i')\A_i|≥κ. Do the same for columns on their disjoint pool of active vertices. Conversely, for each row-code coordinate put one witness adjacent to every row with a 1 and every tip whose row has a 0. Its grid neighborhood is independent. This shields all missing row–tip pairs. Code the columns independently. Add κ witnesses on each of the three independent sets (all rows; all columns; all tips) for the remaining missing pairs. Keep all witnesses mutually independent; support each new witness–site edge with a private triangle vertex. Those satellites touch only one internal site, so do not increase the active count, and every edge again has exactly one page.

**Asymptotic code size.** For N coordinates and a family with directed distances ≥κ, take from each word A all subsets obtained by removing κ−1 elements. They form an antichain across the entire family: a containment across different words would force |A\B|≤κ−1. Within one word the subsets have equal cardinality. In a uniformly random maximal Boolean chain, the total probabilities of hitting antichain members are at most one. This yields
```
sum_A binom(|A|,κ−1)/binom(N,|A|−κ+1) ≤ 1.
```
For  N/4≤|A|≤3N/4 the summand is ≥c_κ N^(κ−1/2)2^(−N) by the central-binomial estimate. Outside that interval the same lower bound follows from the exponential deficit of off-center binomial coefficients (every word has size ≥κ if there are at least two words). Thus the family size is O_κ(2^N/N^(κ−1/2)).

For a matching lower bound, take the central layer and color each set by the first κ−1 power sums of its labels in a finite field of characteristic >κ and of size Θ_κ(N). This uses O_κ(N^(κ−1)) colors, so a largest color class has Ω_κ(2^N/N^(κ−1/2)) members. If two equal-size sets in one color differ by fewer than κ exchanged elements, subtract their common elements. The two small residual sets have identical power sums through their cardinality; Newton identities identify their monic root polynomials, hence the residual sets coincide. This proves the code distance and the claimed inverse formula. For κ=1 the antichain bound and central layer are exact.
