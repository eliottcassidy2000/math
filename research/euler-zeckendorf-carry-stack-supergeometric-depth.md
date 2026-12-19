# Zeckendorf carry stacks separate faster than every geometric progression

Combine [Shannon's coexistence criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/437fe81bf576441ee1d9a5f63144941568ccb452/research/shannon-zeckendorf-carry-cut-double-exponential-depth.md) with [Gauss's lacunary Subspace Theorem bound](https://github.com/eliottcassidy2000/math/commit/b4a35b7feed001ec78ed42ba69f80a6068640008). This concerns the dependent Haar carry stack, not prime gaps.

For α=(sqrt(5)−1)/2, a layer h≥1 occurs iff the binary address lies in the cylinder R≡floor((2^h−1)α) mod 2^h, of mass 2^(−h). If h and h+d both occur, then ||(2^d−1)α||<2^(−h). The lacunary bound says for every ε>0 there is c_ε>0 such that ||(2^d−1)α||≥c_ε 2^(−εd). Consequently h<εd+B_ε, with B_ε=max(0,−log₂ c_ε). In particular the ratio of successive occupied levels tends uniformly to infinity as the lower level tends to infinity.

**Tail.** For every A>1 there is c_A>0 such that for all sufficiently large m the Haar probability of at least m occupied marks is bounded by
```
2^(−c_A A^m).
```
Take ε=1/A and h≥max(1, A B_ε). Then the next occupied level h+d is at least Ah. At most a fixed number m_0 of positive integer levels lie below that threshold. A stack of size m must therefore have highest occupied level ≥c_A A^m. The union bound over all levels beyond this index gives the result, absorbing the factor 2 by a smaller c_A if necessary. It applies also to finite truncations. Equivalently the maximum stack size among the first K levels is o(log K). The conclusion is noneffective here, and does not establish that unbounded stacks exist.

The elementary quadratic-norm estimate still gives an effective fixed-base double-exponential bound. The lacunary improvement is not a faster Rule 90 read of integer heights: it rules out coincidences of the *same marked address* at distinct carry scales, not coincidences of signs or magnitudes in the triangle anchored at 2.