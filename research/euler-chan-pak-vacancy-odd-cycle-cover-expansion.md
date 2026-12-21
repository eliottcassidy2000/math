# Odd-cycle collections give a second exact expansion of the vacancy polynomial

Combine the [vacancy path-cover identity](https://github.com/eliottcassidy2000/math/blob/6fc30ed980a70c6d6f9c403b1f097c3db14cdf58/research/euler-chan-pak-vacancy-path-cover-newton-basis.md) with the [Rédei–Berge power-sum formula](https://arxiv.org/html/2307.05569). For a collection D of vertex-disjoint directed odd cycles of length ≥3, let b(D) count the cycles and h(D)=Σ_(C∈D)(|C|−1). The empty collection is included. Then, for all k≥1,
```
F_T(n+k) = Σ_D 2^b(D) k^(n−1−h(D)).
```
In particular the positive power-basis coefficients count weighted odd-cycle collections by their reduction in the number of parts. This specializes to the known Rédei–Berge weighted cycle sum for Hamilton paths at k=1. Only degrees congruent to n−1 modulo two occur.

To prove it, fix k named symbols. The principal specialization U_T(1^k) counts assignments of each vertex to one symbol together with one directed path through each nonempty symbol class. In the descent convention of Grinberg–Stanley the paths temporarily use the opposite directions; reversing each internal path gives the asserted count. Partitioning by the number j of nonempty symbol classes yields U_T(1^k)=Σ C_j(k)_j=kF_T(n+k). On the power-sum side p_d(1^k)=k for each d. A collection D together with singleton cycles gives n−h(D) total cycles; the power-sum theorem attaches weight 2^b(D). Divide both expressions by k, obtaining the identity. This evaluation is a proved specialization, not a new proof of the underlying power-sum theorem.

## The actual first five-vertex distinction

At size five there can be no two disjoint nontrivial odd cycles. Consequently
```
F_T(5+k) = k⁴ + 2 c₃(T)k² + 2 c₅(T).
```
The [two locally separated masks](https://github.com/eliottcassidy2000/math/blob/787e2e983ca082abfbeed7af24c72805788ec2c6/research/tournament-prime-local-correlation-k4-k5-exact-dictionary.md), 40 and 41, both have c₃=4. But they have c₅=3 and 2 respectively:
```
mask 40: directed cycles rooted at 0: 04132, 04213, 04321
mask 41: directed cycles rooted at 0: 04132, 04213
```
Their vacancy polynomials differ by the constant 2, so their directed path-cover lists differ *only* in Hamilton paths (15 versus 13). At the large-q end the same constant is a fourth-order normalized log effect, because both unnormalized polynomials have leading degree four and the same preceding coefficients.

For n=6 the constant parity restriction gives exactly k⁵+2c₃k³+(2c₅+4d₃₃)k, where d₃₃ counts unordered pairs of disjoint directed triangles. Thus five-cycles and disjoint triangles now share one coefficient, with different integer weights. This is an exact explanation of how adding a sixth vertex changes the vacancy read, not a proof of Chan–Pak.
