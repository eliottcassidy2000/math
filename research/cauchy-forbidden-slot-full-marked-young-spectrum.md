# Every named-slot budget has an exact Young spectrum

[Euler's slow-mode budget](https://github.com/eliottcassidy2000/math/blob/53b236a638f98d758f41c2c5b598a66d2a8ae6b9/research/euler-forbidden-slot-order-probe-optimal-budget.md) gives the factor min(j,k−1) for the first order-sensitive component. Here is the complete answer at all eigenspaces. In the [ordered slot walk](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md), let m be names, k recorded slots, r=m−k>0, and w≥0 the weight of swapping two recorded slots. Observe the unordered recorded set plus the contents of any j specified slots. For every pair of Young types λ⊢m, μ⊢k with λ/μ a horizontal r-strip, the rate stays unchanged but its multiplicity becomes
```
f^λ f^(μ/(k−j)).
```
The skew shape removes a first-row diagram of length k−j; the multiplicity is zero if it does not fit. Rates coinciding numerically are counted with their combined multiplicities. In particular type μ first appears at precisely j=k−μ₁ marks, regardless of numerical ties. Any nontrivial slot type still needs k−1 marks for its **entire** isotypic contribution.

**Proof.** The report functions are exactly the invariants of S_(k−j) permuting the unnamed slots. Averaging over that subgroup commutes with the walk and acts only on the right slot factor V_μ in the linked decomposition. Successive Young branching from S_k to S_(k−j) counts the copies of the trivial type (k−j) by standard tableaux of the intervening skew shape. The left name factor V_λ is unchanged. If at least two slots are unnamed and every vector in a nontrivial V_μ survived, one transposition in that subgroup would act trivially and, by conjugation, every transposition of S_k would act trivially, a contradiction. For μ=(k−1,1) this reduces to Euler's min(j,k−1).

## The slowest newly visible rate at order depth d

Fix d=k−μ₁, 1≤d≤k−1. Write a=k−d and let μ* be the diagram formed by filling rows of length a until the remaining size is <a, then one shorter row if needed. Put λ*=(a+r,μ*_2,μ*_3,…). The slowest rate among components first appearing at d named slots is
```
r d + w[binom(k,2)−c(μ*)],
```
where c sums column minus row over boxes. If w>0 the minimizing types are exactly (λ*,μ*); for w=0 all μ of first-row length a tie when λ extends its first row by r boxes. At the first budget d, the visible multiplicity of the unique minimizing pair for w>0 is f^λ* f^(μ* without its first row).

To see the minimum, for fixed μ the largest possible content of λ is uniquely obtained by extending the first row with all r boxes (the horizontal-strip bound in the linked spectrum). That yields replacement rate r(k−μ₁). The content c(μ) strictly increases under upward box transfers in dominance order. Among partitions with first row a, packing the other rows greedily gives the unique dominance-maximal diagram μ*. This proves the rate and its qualifications. When 2d≤k, the minimizer is the two-row diagram (k−d,d); the minimal rate is **rd+w d(k+1−d)** and exactly one slot-side dimension per name tableau first becomes visible. For d=1 this is r+kw, the previously observed first hidden mode.

For example at m=8,k=5, the first rates for d=1,2,3,4 are respectively 3+5w, 6+8w, 9+12w, 12+20w. At d=3 the diagram is (2,2,1), whose two-row remainder after the marked read has two standard tableaux; it is already qualitatively different from the d=1 or d=2 mode.

This is an exact budget for observing named order modes. It does not say that an arbitrary short report reconstructs the whole injection or that any of these spectral constraints yield actual prime adjacency. Compare [the row/slot distinction in forbidden rectangle parity](https://github.com/eliottcassidy2000/math/blob/9685d8df421714ba4d21a85cd1364121b5cf8b4c/research/nemenyi-gilbreath-forbidden-rectangle-parity-transpose-and-sharp-leak.md) and the [contingency-table repair law](https://github.com/eliottcassidy2000/math/blob/e98a165944d46b20fe975d773947052843726a9a/research/cauchy-gilbreath-permutation-repairs-fixed-contingency-table.md).
