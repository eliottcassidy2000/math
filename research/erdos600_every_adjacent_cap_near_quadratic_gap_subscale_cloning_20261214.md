# Erdős #600: every adjacent cap has a nearly quadratic gap infinitely often

Let F_b(n) maximize the number of edges when every edge lies in at least one and at most b triangles. For **every fixed b≥1 and every ε>0**, arbitrarily large n satisfy
```
F_(b+1)(n)−F_b(n) > n^(2−ε).
```
This extends the [dyadic gap theorem](https://github.com/eliottcassidy2000/math/blob/81c9dcd4f7ec26b394bf906b37d584aaee8adb1f/research/erdos600_dyadic_scale_averaged_gap_20261214.md) from b→2b to every individual adjacent pair. It does not prove the pointwise divergence conjectured in #600.

## A fractional clone move with only quadratic relative loss

Let G have m vertices and F_b(m) edges, and select a uniform k-subset to clone, p=k/m≤1/2. Replace a selected vertex by two independent twins and each base edge by its entire cross block. Each edge copy over xy now has its original page count plus the number of selected old common neighbors. Call an old edge bad if at least two of its old common neighbors were selected; its probability is ≤binom(b,2)p² by the union bound and sampling without replacement.

Delete every base triangle containing any bad edge, interpreting this as keeping the **union of whole cross-block triangles** over all the other base triangles. In particular an old edge loses its block only if all its old triangle witnesses were bad-contaminated. Every lost block lies in some triangle incident to a bad edge; there are at most 3b times the number of bad edges such blocks, and each costs at most four edges. Every surviving edge is still covered by a retained triangle, has no new common neighbors outside the blowup, and lies over a nonbad edge, so has at most b+1 pages. This simultaneously meets both book bounds. The intact blowup has expected edge multiplier
```
1+2p+k(k−1)/(m(m−1)) = (1+p)²−p(1−p)/(m−1).
```
Consequently, writing a_b(n)=F_b(n)/n², for a constant C_b,
```
a_(b+1)(m+k) ≥ (1−C_b(p²+p/m)) a_b(m).
```
The rounding term comes only from choosing a fixed number of clones.

## A slow expanding sequence pays a finite cumulative loss

Write g(n)=F_(b+1)(n)−F_b(n). Start at arbitrary large m₀=m and let
```
p_j=c/(J+j),  k_j=ceil(p_j m_j),  m_(j+1)=m_j+k_j,
```
where c>2/ε and J is a fixed sufficiently large integer depending on b,c. Put p'_j=k_j/m_j. Then p'_j≤p_j+1/m_j and
m_j≥m∏_(i<j)(1+p_i)≥c_(c,J)m(1+j/J)^(c/2).
In particular p'_j≤1/2, ∑(p'_j²+p'_j/m_j) is finite, and by taking J and then m large the product Π of all factors 1−C_b(p'_j²+p'_j/m_j) is bounded below, say by 1/2. Each step gives
```
a_b(m_(j+1)) ≥ (1−error_j) a_b(m_j) − g(m_(j+1))/m_(j+1)².
```
Iterate and use the fixed-book upper bound a_b(n)→0 from the triangle removal lemma. All weights on the nonnegative g terms are at most one, so
```
(1/2) a_b(m) ≤ ∑_(j≥1) g(m_j)/m_j².
```
If g(n)≤n^(2−ε) for all sufficiently large n, the right side is O_(b,ε)(m^(−ε)), since cε/2>1. This contradicts F_b(m)≥F₁(m)=m^(2−o(1)), the Ruzsa–Szemerédi/Behrend lower bound used in the dyadic result. The key is to let the scale continue growing while the local two-clone defect becomes summable. The argument does not locate a large gap within a fixed interval of all starting sizes.

## Behrend-scale strengthening

If F₁(m)/m²≥exp(−B√log m) for a fixed Behrend constant B and all sufficiently large m, then for **every A>B**, and every fixed b, arbitrarily large n have
```
g(n) > n² exp(−A√log n).
```
Use the same argument with p_j=(J+j)^(−2/3) instead. The squared losses still sum to an arbitrarily small quantity as J grows. The lower bound on log(m_j/m) is c(j^(1/3)) for j≥J up to adjustment of the fixed constant (or use c[(J+j)^(1/3)−J^(1/3)] for all j), by summing log(1+p_i)≥p_i/2. The ceiling rounding loss remains summable. If all gaps were at most the displayed threshold, the tail inequality would give
```
a_b(m) ≪_{A,b,η} exp(−A(1−η)√log m)
```
for every 0<η<1. Indeed √(L+S)≥(1−η)√L+√(2η−η²)√S by Cauchy–Schwarz, and the residual weights in j are summable because S grows at least as a constant times j^(1/3) up to a fixed offset. Choose η with A(1−η)>B, a contradiction. In particular the limsup lower bound has the same square-root-log scale as the known lower bound for F₁ itself, rather than merely giving a separate statement for every fixed power ε.
