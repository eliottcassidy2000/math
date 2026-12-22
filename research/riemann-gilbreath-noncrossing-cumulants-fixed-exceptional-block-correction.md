# The clean-bank first correction depends only on exceptional vertices

Parmenides's even pair and odd one-triple fractions are e^-1(1-5/(2K)+O(K^-2)) and e^-1(1+1/(2K)+O(K^-2)), respectively, extending [Lagrange's noncrossing cumulant criterion](https://github.com/eliottcassidy2000/math/blob/74a34108046079edbd1217290f0875223d0ed404/research/lagrange-gilbreath-coarse-single-high-clean-banks-noncrossing-cumulants.md). Here is the general fixed-exceptional-block law.

Partition K cyclically ordered labelled vertices uniformly into m pairs and a fixed list of labelled larger blocks of sizes b_1,...,b_t>=3. Put B=sum b_i, K=2m+B. A bank's noncrossing hull is one block iff there is no proper closed cyclic interval (a union of component blocks). The probability of this is
```
e^(-1) [1+(B-5/2)/K+O_B(K^-2)].
```
In particular two triples give correction +7/(2K), a single quadruple gives +3/(2K); t triples give (6t-5)/(2K). Larger blocks are not interchangeable at second order, but their total vertex count is the only first-order parameter. This is a conditional distribution on the block-size pattern, not a statement that more than one exceptional block is degree-minimal or has the same physical lift multiplicity.

## Adjacent-pair contribution
Let A count adjacent pair blocks in the cyclic order. The r-th inclusion-exclusion term is
```
E binom(A,r) =
 K/(K-r) binom(K-r,r) * 2^r (m)_r / (K)_(2r)
 = 1/r! * [1 - (r^2+(2B-3)r)/(2K) + O_B((1+r)^4/K^2)].
```
The first factor counts disjoint adjacent edges of the K-cycle. The second factor is their specified simultaneous matching probability. Expand logarithms for r<=R=ceil(4 log K/log log K); the stated polynomial remainder is uniform. The neighboring factorial-moment Bonferroni bounds have difference at most 2^R/R!=O(K^-3) for large K; the summed error against 1/r! is O_B(K^-2). Since sum (-1)^r r/r! = -e^-1 and the corresponding r^2 sum is zero, absence of adjacent pair blocks has probability e^-1[1+(B-3/2)/K+O_B(K^-2)].

## Other closed intervals
Subject to no adjacent pair, a closed interval of four pair-only sites has exactly the crossing pairing, whose probability at any specified position is 2^2 (m)_2/(K)_4=K^-2+O_B(K^-3). Conditional on it, the remaining K-4 sites have the same B; absence of adjacent pairs is the previous probability up to O_B(K^-1), since deleting the four sites creates only one artificial adjacent edge. Distinct candidate four-site crossing intervals either are disjoint or prescribe conflicting matches. Their double-count correction is O(K^2*K^-4)=O(K^-2). Thus this obstruction subtracts e^-1/K+O_B(K^-2).

For a fixed interval of size j containing precisely specified larger blocks of total size v and u pairs, j=v+2u, the probability it is closed with those block types is binom(m,u)/binom(K,j), summed over the finitely many larger-block subsets. Restrict to j<=K/2 since the complement is also closed. If u<=2 and v>=3, the probability times K is O_B(K^(1-u-v))=O_B(K^-2). If u>=3, the denominator is >=binom(2m,2u)>=binom(m,u)^2 (choose u out of each of two halves), and the sum of inverse binomial coefficients over 3<=u<=m/2+O_B(1) is O_B(m^-3). Multiplying by K and the finite larger-block subsets gives O_B(K^-2). The remaining pair-only sizes are exactly 2 and 4, already accounted for. This completes the error bound and proves the formula.

## Three fresh archival lenses
- [Fixed-quota selector first Poisson correction](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/hardy-selector-first-finite-correction-poisson.md) uses factorial-moment bounds to justify the signed finite correction instead of formal Poissonization.
- [June LRC eight-sector associativity cumulant tower](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/04-computation/lrc_k8_associativity_cumulant_tower_kps.py) separates triple information from pair statistics. Our first correction has a linear contribution from all exceptional vertices despite the leading Poisson term being unchanged.
- [Second dyadic Lonely Runner grid with antipodal chords](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/lonely-runner-second-dyadic-grid-cycle-chord-matching.md) insists on circular physical endpoints and counts matchings as marked gap compositions. Here the cyclic adjacent-edge factorial term likewise cannot be replaced by independent slots.

Latent-register enumeration only; no actual-prime apex recovery or leading-wall theorem.
