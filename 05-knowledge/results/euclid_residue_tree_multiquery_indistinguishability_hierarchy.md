# A hierarchy of anonymous multi-query residue-tree collisions

The [eight-mark four-slot collision](https://github.com/eliottcassidy2000/math/commit/da7a50b7bd37ff02feb2f6a31b8cda9a1cef27ea) extends to many probes, even when the observer retains *all pairwise p-adic distances between its queries*. At every prime p, for every ℓ≥0, there are nonisomorphic rooted residue trees of 8·4^ℓ integer marks with the same full local Smith list, for which the first distinguishing number of independent Haar probes is exactly 2^(ℓ+1) in the model below. This is not a claim that an observer allowed to choose addressed query locations needs that many.

A query report contains the sorted valuation vector and the exact same-integer/independent likelihood ratio of its marked valuation cell. A k-query observation also contains the full labeled matrix v_p(X_i−X_j) between the query samples; the mark labels and the absolute digits of each query are not retained.

## Base: two probes see the hidden sibling pairing

In the four depth-two slots in two pairs, take pair-type depths (a,c)|(b,b) versus (a,b)|(b,c), a<b<c. Each type ℓ consists of two marks at mutual local valuation ℓ inside the slot. The one-probe data and full Smith list agree by the starting construction. For a probe entering that slot the probability its two local valuations are both ≥h is p^(−h) if ℓ≥h, zero otherwise.

Ask that the two probes occupy sibling distinct slots (identified by both entering occupied slots and having mutual valuation one). In the first slot ask for both local valuations at least b; in the second ask for both at least c. This has probability zero in the first layout and p^(−4−b−c) in the second, because only the ordered (b,c) siblings qualify. Entering an occupied slot and extracting its two local valuations is visible from the sorted vector. For (a,b,c)=(0,1,2), direct enumeration at p=2,3,5 confirms probabilities 0 and p^(−7).

## Squaring the observation order

Suppose U,V, each of size n, already have the same laws for fewer than k probes, and different k-probe laws μ_U,μ_V. Put four rescaled copies into the same four depth-two slots and arrange them as
```
A=(U,U)|(V,V),       B=(U,V)|(U,V).
```
The outer skeleton is transitive on its four occupied slots under digit-permutation isometries. Every probe in a slot sees the same padding outside its template (2n zeros and n ones); its inside valuations shift up by two. Its likelihood ratio is multiplied by a constant depending only on n and p, since exact marked-cell mass gains p^(−2), the n independent internal masses each gain p^(−2), and the 3n outside values are fixed. Thus the local marked likelihood is recoverable after normalization. Queries in empty branches have fixed valuation padding under either arrangement. Cross-slot probe distances depend only on the common outer skeleton. Each slot retains the common Smith list, and the usual residue-tree merge therefore gives identical full local Smith lists.

With fewer than 2k probes, at most one slot receives k or more. At all other slots the local distributions are identical irrespective of template, including the distances among probes there. If there is a unique large slot, average over the outer skeleton symmetries: its position in the four slots is uniform, so the large-slot law is the same mixture of U and V in both arrangements. Formally one can group mod-p² placement patterns (also recording empty-branch placements) by their skeleton symmetry orbits; every pattern with one large slot gives equal weight to each of the four possible slots in its orbit. Thus all observations with fewer than 2k probes agree.

For 2k probes, restrict to the visible event that the first k are in one occupied slot and the other k in a distinct sibling slot. This asks for valuations at least two within each group and exactly one across groups, with occupancy inferred from the sorted vectors. Both charts have four ordered sibling placements, all equal probability. After stripping the local padding, the difference of the conditional two-group laws is
```
(1/2)(μ_U ⊗ μ_U + μ_V ⊗ μ_V − μ_U ⊗ μ_V − μ_V ⊗ μ_U)
 = (1/2)(μ_U−μ_V) ⊗ (μ_U−μ_V),
```
which is nonzero. The trees are inequivalent because their two occupied first-digit branches contain different unordered pairs of distinct template types. Recursing doubles the first distinguishing query count while quadrupling the number of marks.

The construction retains all query-to-query distances but not their absolute addresses. In particular it is stronger than matching a one-probe likelihood histogram yet weaker than matching labeled residue-tree data. It concerns a local comparison at any chosen prime, not simultaneous equality of global integer invariants at all primes.
