# Ballot panels attain the exact anonymous-wheel draw budget

The [sharp number of unequal-hit panels](https://github.com/eliottcassidy2000/math/blob/e002e992f828e6f536006f63b298678918413894/research/lagrange-gilbreath-pooled-wheel-sharp-named-panel-count.md) is L=binom(M,m), m=floor(M/2), for M holes. A different construction attains not only this number but every depth budget simultaneously. You need at least L−binom(M,d) panels with more than d single-hit steps, for each 0≤d<m. This is sharp simultaneously for all d, so the least total number of steps across the panels is
```
m L − Σ_(d=0)^(m−1) binom(M,d).
```
For four holes, six complete count laws need just seven steps in total: depths 0,1,1,1,2,2. The depth-zero panel is the initial pooled count law, before any draw. No Vandermonde bases or exponentially long runs are needed.

## Lower bound on the depth histogram

For a layer of inclusion moments indexed by k-sets S, the row of a panel with at most d steps is a polynomial in the indicators of S, of degree at most d, since every single-hit factor has degree one. On the middle layer k=m, the space of degree-at-most-d functions has dimension at most binom(M,d): each monomial of degree j<d is a nonzero scalar multiple of the sum of all degree-d monomials extending it, by direct counting on the layer. Thus deeper panels have to supply at least L−binom(M,d) missing dimensions. This also holds along the transcript at an interior law for deterministic adaptive designs: any residual null direction in the middle-layer inclusion coordinates preserves that transcript and all subsequent panel choices. Summing the depth-tail bounds gives the total-step lower bound.

## Matching construction

A ballot subset A={a₁<…<a_s} of [M] satisfies a_i≥2i. There are binom(M,s)−binom(M,s−1) such sets at each s≤m: in the word specifying membership, reflect the prefix up to the first excess of selected over unselected positions to biject nonballot s-subsets with (s−1)-subsets. Take one panel per ballot set. On its s steps, hit each named site in A once in its own step with probability 1−δ, where 0<δ<1; the other outcome is no hit. Thus the survival coefficient for S is δ^|A∩S|. No ordinary equal-hit CRT panel is claimed to implement this synthetic design.

For fixed k use only A of size at most min(k,M−k). Let y_A be that panel's kth final binomial moment. Define u_B=Σ_(|S|=k) m(S) 1[B⊆[M]∖S]. Then
```
y_A = Σ_(B⊆A) δ^|A∖B| (1−δ)^|B| u_B.
```
The ballot family is hereditary, so this is triangular with nonzero diagonal. Subset Möbius inversion gives
```
u_A = (1−δ)^(−|A|) Σ_(B⊆A) (−δ)^|A∖B| y_B.
```
This change alone has row absolute sums ((1+δ)/(1−δ))^|A|; it is not a claim about the conditioning of the full inclusion inverse.

The remaining matrix is the integral ballot inclusion basis, a form of [Bier’s canonical bases for subset modules](https://cpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/csx_hypercube-vm2v4a.pdf#page=3). Here is a short verification. On the r-layer of subsets of [n], take rows 1[A⊆S] for ballot A of size ≤min(r,n−r). For r≤n/2 split rows and columns by whether they contain n. The block with A containing n and S avoiding n is zero. The diagonal blocks are the inclusion bases at (n−1,r) and (n−1,r−1). At 2r=n, no ballot A of size r avoids n, so the first block still has exactly the needed rows. The r=0 case is immediate. For r>n/2, complement the columns; each row expands as Σ_(B⊆A)(−1)^|B|1[B⊆Sᶜ], a triangular integral transformation of determinant ±1, reducing to r≤n/2. Induction yields unimodularity. Use it at r=M−k to recover every m(S), then invert the usual Boolean inclusion coordinates to recover the early law.

The construction uses depth s for exactly binom(M,s)−binom(M,s−1) panels, attaining each bound. This is an exact synthetic observation theorem, not an inference about actual prime adjacency.
