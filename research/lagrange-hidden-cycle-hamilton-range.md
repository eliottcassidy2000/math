# Hamilton counts on a subcritical hidden-cycle deck

Let Z(T)=H(T)/(n!/2^(n−1)), and use the uniform labelled tournament, independent angle erasures, and exact named scores of the [subcritical critical-window law](https://github.com/eliottcassidy2000/each-problem/commit/983ef570188e4a88c42d70e7124197cdb9046c2a), with fixed λ<2. If Del is the range of Z over all consistent completions, then
```
Del = O_p(n^(-5/2)).
```
Thus graph ambiguity can survive even while its effect on the normalized Hamilton count is much smaller than the ordinary n^(-1/2) score fluctuation. This is a tightness bound, not a lower bound or a fixed-score conditional limit.

## Walsh influence after the two score reads are removed

Write P for the degree-two Walsh part of Z. It is a function solely of the named score vector. Set a_n=(n)_2²/[2(n)_4], in falling-factorial notation, and set
```
F = Z−1−P−a_n(P²−E P²).
```
By the [fourth-level count](https://github.com/eliottcassidy2000/each-problem/commit/df3c2ae3a4468edd1f33616937b06c4a9d8e6c17), the choice a_n cancels the whole vertex-disjoint two-wedge term exactly. The remaining low-degree energy is O(n^(-3)): the four-edge connected path and shared-vertex wedge products have O(n⁵) supports with O(n^(-4)) coefficients; shared canceled edges contribute degree two at O(n³·n^(-6)+n⁴·n^(-8)). By the [uniform even-Walsh tail](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38), the sum of degree times energy in levels ≥6 is likewise O(n^(-3)), using the factorial bound on the individual shells. Hence Σ_j j E_j(F)=O(n^(-3)).

The function F is invariant under relabeling. Squared Walsh coefficients are permuted by any relabeling (coordinate signs may change), so each one of the binom(n,2) coordinates has exactly the same total influence, O(n^(-5)). For a fixed set B of m arc variables, let τ_B reverse all of them. Only monomials meeting B oddly contribute to F−F∘τ_B, so Parseval and the union bound on influence give
```
E |F(T)−F(τ_B T)|² ≤ C m n^(-5).
```
If B supports a specified directed cycle union, reversing it preserves all scores, so the difference is exactly the corresponding difference of Z on that event. Conditioning on a fixed orientation of those m arcs costs at most 2^m in the bound. No particular cycle orientation is used in the unconditional influence calculation.

## Simultaneous bound on the deck

From the [whole completion-deck law](https://github.com/eliottcassidy2000/math/commit/4245bc83756bd092c8fea8aab46d103dc315f7a7), with probability as close to one as desired, all feasible reversals are unions of at most R vertex-disjoint directed isolate cycles of length ≤K, for fixed R,K chosen sufficiently large. For any specified union with m≤RK edges and fixed directions, the erasure event that all its m variables are isolated has probability O_{R,K,λ}(n^(-m)), independent of the orientation. There are O_{R,K}(n^m) possible named directed unions of that size. Sum the preceding squared-difference bound weighted by the erasure and orientation restrictions over all possible unions. The expected sum is O_{R,K,λ}(n^(-5)). Markov then bounds the largest difference from the planted board at scale n^(-5/2); the range is at most twice that largest difference. Allow the probability of the preliminary exceptional event to tend to zero by enlarging R,K. This proves the stated tightness without assuming a uniform tail for the full untruncated deck.

Archive parallels: the [fourth-level coefficient archive](https://github.com/eliottcassidy2000/each-problem/commit/df3c2ae3a4468edd1f33616937b06c4a9d8e6c17) removes the shared quadratic score signal; the [tail estimate](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38) controls all omitted degrees; the [cycle overlap correction](https://github.com/eliottcassidy2000/each-problem/commit/61e49d7b61ee41164093f687265656efde3d9117) separates literal overlapping supports from a trace. No deterministic regular-board range follows from this uniform-tournament influence proof.
