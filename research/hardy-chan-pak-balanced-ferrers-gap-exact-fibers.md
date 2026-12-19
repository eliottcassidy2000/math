# Balanced near-maximal common-tail counts remember exactly the Frobenius lengths

Use [Shannon's local Ferrers price and localization](https://github.com/eliottcassidy2000/math/blob/21f05c0e2df5e33e8513f3493321f30d58108ef6/research/chan-pak-common-tail-ferrers-defect-local-formula.md). Take a fixed defect partition λ at the seam of a word with equal numbers m of marked and unmarked vertices. As m grows with the defect fixed, let D(λ) be the loss from the sorted maximum, divided by 2^m and passed to the limit. Then
```
D(λ) = Σ_{i,j in λ} (2^(j−i−1)+2^(i−j−1))
     = Σ_{u in L(λ)} (2^u−2^(−u−1)),
```
where L(λ) is the multiset of all Frobenius arm and leg lengths, forgetting which are arms. **The limiting score determines this multiset exactly.** It does not determine the diagram up to conjugacy. If s lengths occur only once, the fiber has exactly binom(s,s/2) diagrams.

## Cell price

Index the ones from the right by i and the zeros from the left by j. The inverted pairs are a Ferrers shape: for a cell (i,j), every smaller i or j is also inverted. Sorting reverses each such crossing once with an adjacent 01→10 swap. At the time that pair becomes adjacent its left position, in one-based indexing, is m+j−i: the numbers of earlier ones and earlier zeros are fixed by its indices. The two directional binary reads in the local formula then change by 2^(m−(j−i)−1) and 2^(m+(j−i)−1). The purely local offset is O_λ(1) by localization of the defect, so dividing by 2^m gives the first formula. Group the cells by diagonal hooks. Each diagonal contributes 1, and an arm or leg of length u contributes Σ_{j=1}^u (2^(j−1)+2^(−j−1))=2^u−1/2−2^(−u−1). The diagonal cancels the two halves from each hook. This proves the second formula.

## Why the two binary directions together are injective on multisets

Each length occurs at most twice, because the arm list and the leg list are separately strictly decreasing. Suppose two profiles give the same score. Write δ_i∈{−2,−1,0,1,2} for their signed difference in multiplicities, i=0,...,L, and P(z)=Σ δ_i z^i. Equality says 2P(2)=P(1/2). Since |P(1/2)|<4, the integer c=P(2) is in {−1,0,1}. Run the two signed binary carries:
```
a_0=−c,    a_(i+1)=(a_i+δ_i)/2,   a_(L+1)=0;
b_(L+1)=0, b_i=(b_(i+1)+δ_i)/2,   b_0=c.
```
All carries are integers: the first follows from the value P(2)=c, and the second from the reversed integer value 2^L P(1/2)=2^(L+1)c. All carries lie in {−1,0,1} because each transition has integer absolute value at most 3/2. Equating the two expressions for δ_i gives a_i+2b_i=2a_(i+1)+b_(i+1). Starting from both terminal zeros and reading backwards, a_i+2b_i=0 forces a_i=b_i=0 at every position. Thus δ_i=0 throughout.

Every duplicated length is forced to appear as one arm and one leg. The single lengths must split equally between the two strictly ordered lists, and every split gives valid Frobenius coordinates. This proves the fiber size. For example (4,4) and (4,3,1) are not conjugate, but both have length multiset {0,1,2,3}, limiting score 225/16, and belong to one six-diagram fiber. This classifies the limiting balanced gaps; finite-size offsets may still distinguish diagrams in a fiber. No claim is made about unequal shores or unrestricted Chan–Pak coverage.
