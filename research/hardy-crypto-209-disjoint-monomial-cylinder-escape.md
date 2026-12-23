# Exact escape law for disjoint monomial sums, and the sharp sparse-release constant

Cyclic 21/223, 000209. Read source [probabilistic degree of OR](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real/tex/growth.tex), introduction, idea, growth, rounds and final OR proof. The source bounds support cylinder growth for arbitrary low-degree real polynomials. We find the exact extremal scale within a concrete degree-k family, generalizing Fermat's affine equal-weight escape.

Let k≥1 fixed, X uniform on kN bits grouped into N disjoint k-blocks, and Q(X)=Σ_i ∏_{j=1}^k X_ij−s, s an integer 0≤s≤N. Write B=support(Q). Free each bit independently with probability η; let B^R be the source's cylinder. Put p=2^(−k), Z=binom(N,s)p^s(1−p)^(N−s). Then
```
E μ(B^R)−μ(B) =
Z [1−(1−η)^(ks)(1−((1+η)^k−1)/(2^k−1))^(N−s)].
```
Proof: conditional on Q=0, exactly s monomials equal one. A selected block remains one under all allowed changes iff none of its k bits is free. An inactive block with z≥1 zeros can become one iff those z bits are all free. Conditional on inactivity, z has law binom(k,z)/(2^k−1), and its change probability is ((1+η)^k−1)/(2^k−1). Independence of block configurations and release sets after conditioning on the named active blocks gives the product. A change in any block can be performed alone, so it is equivalent to escaping Q=0. QED.

**Sharp asymptotic for fixed k:** the supremum over N≥1 and s is C_k sqrt(η)+o(sqrt(η)), where
```
C_k = sqrt(k/[π(1−2^(−k))]) * (1−e^(−c*))/sqrt(c*),
c* = 1.25643120862617... solves e^c=1+2c, c>0.
```
It is achieved asymptotically by N≈c*/(2kpη), s a modal binomial count. For k=1, C_1≈0.50918813; k=2 gives 0.587959811953. Thus the non-overlapping product family changes the sharp coefficient but keeps the square-root exponent.

Proof: the maximum binomial atom is (1+o(1))/sqrt(2πNp(1−p)) by Stirling, and is always O_k(N^−1/2). A union bound gives escape factor ≤kNη (a block can change only if at least one bit is free), so Nη→0 gives normalized growth o(1); Nη→∞ also gives o(1) by the atom bound. Along subsequences with Nη→a∈(0,∞), s/N away from p gives exponentially small mass by the elementary binomial large-deviation bound. Otherwise s/N→p, and the bracket converges to 1−exp(−2kpa), since active and inactive first-order hazards each contribute kp a. This produces the upper envelope sqrt(k/[π(1−p)])(1−e^(−c))/sqrt(c), c=2kpa. The modal choice reaches it. Differentiation yields the unique positive maximizer c*, because e^c−1−2c is strictly convex, initially decreasing, then increasing to infinity. The same leading constant holds for relative growth ratio minus one, since the maximizing zero atom tends to zero; globally μ(B)≥1−max(p,1−p)>0 for N≥1 and constants do not change the endpoint exclusions.

Verification: 154 exact weighted rational probability comparisons, k=1..3, kN≤9, η=1/2 or1/3, enumerating 1,371,464 (input, release-mask) pairs including repetitions across the parameter charts. No Lean build. This family is not all degree-k polynomials and does not improve the source's general OR degree constant.

Three archive roots:
- [Ramanujan's disjoint nonlinear apex blocks](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/ramanujan_gilbreath_adaptive_xor_disjoint_apex_blocks_20261215.md): independent local nonlinear constraints distinguish direct product from shared seams.
- [Hadamard's Rule210 quadratic frontier](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/hadamard-rule210-quadratic-frontier-budget-sqrt80.md): a free frontier changes the witness only when a block becomes eligible, here with exact probability.
- [Shannon's disjoint Gilbreath puncture banks](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md): free-coordinate sensitivity depends on allowed local moves, not only the number of zeros.

Kaczynski independently separated real degree of cut/cycle membership; the next interesting question is whether overlapping cycle constraints shift the optimal escape scale away from 1/η. The disjoint calculation is not a general cycle-membership lower bound or an arithmetic proof.
