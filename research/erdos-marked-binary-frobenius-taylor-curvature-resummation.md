# Resumming the first binary denominator in a marked Frobenius comparison

**PROVED, local.** This resolves the depth-one binary seam of the [first-denominator comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9d2bc19c26985018e88ead1901d1397a0e099/notes/marked-taylor-p-curvature-first-denominator.md) under nilpotent reduced curvature. It neither identifies a block in the released Lean code nor supplies global gluing. The general geometric context is [Ogus's crystalline comparison](https://arxiv.org/abs/2204.06621).

Work over a 2-adically complete, 2-torsion-free smooth ring A with commuting étale coordinates t_i. Let M be finite locally free with an integrable connection and a marked locally direct summand L. Write D_i=∇_(∂/∂t_i) and fix a frame adapted to L. Let ψ,φ be actual Frobenius lifts with φ(t_i)−ψ(t_i)=2h_i. The reductions K_i=D_i² mod 2 are the coordinate 2-curvatures, because the squared coordinate derivations vanish in the étale chart in characteristic two. Assume all K_i are nilpotent. They commute by integrability. Put
```
B = Σ_i h̄_i² F* K_i,
X = B + B² + B⁴ + B⁸ + ⋯ .
```
Here F is the common reduction of the two lifts; the sum is finite because the summands of B commute and are nilpotent. If S is the graph of the Taylor transport of L and S_≤1 is the graph obtained using the constant and all linear Taylor terms, then
```
(S−S_≤1)/2 = π X|_(F*L̄)      mod 2,
X + X² = B.
```
Thus the binary digit is the **Artin–Schreier resummation**, not just B itself. Nevertheless it vanishes exactly when B preserves the pulled-back marked subbundle. This last equivalence is for the *weighted curvature in this shift*, not for each coordinate separately.

## Proof

The usual integral Taylor matrix has, for a multi-index k, entries obtained by evaluating D^k on the frame and applying ψ, then multiplying by ∏ (2h_i)^(k_i)/k_i!. It converges: if K_i^N=0 then D_i^(2N) carries M into 2M, and D_i is base linear and preserves powers of 2. Iterating makes the Taylor matrices for large indices arbitrarily divisible by 2. The elementary coefficient identity v₂(2^k/k!)=s₂(k), the count of one bits, shows that an index surviving in the *difference from the linear truncation* modulo four must have just one nonzero coordinate and that coordinate must be 2^j, j≥1. After division by two, its coefficient is h̄_i^(2^j), since the odd part of the factorial is a unit reducing to one. Its reduced operator is F*(K_i^(2^(j−1))). Mixed coordinates first contribute at valuation two, so they do not enter this digit. Summing and using commutativity in characteristic two gives exactly the displayed X.

Both Taylor matrices are identity modulo two, so their difference divided by two moves the graph at the first digit only through the off-diagonal block from the marked subbundle to the quotient. This makes the digit independent of the choice of complement in the reduced fiber. The equation X+X²=B telescopes. If B preserves the mark, every power of B does as well; conversely if X preserves it then X+X² does. This proves the vanishing criterion despite the additional higher Taylor terms.

## Sharp truncation boundary

If K_i^N=0 for every i with N≥2, all contributing Taylor degrees are at most the largest power of two ≤2(N−1); for N=1 the whole correction vanishes. This bound cannot be lowered uniformly. Use one coordinate with constant nilpotent shift J on a chain of 2N basis vectors, L the first basis line, and h=1. Then J² has nilpotence index N, and every surviving degree 2^j≤2(N−1) lands on a distinct basis vector. The largest one cannot cancel. The rank-five example in the preceding note is the first instance beyond the quadratic read. For instance N=5 has nonzero degrees 2,4,8, not degrees 3,5,6 or 7, all at this same digit.

The precise bridge to the prior binary stencil work is the one-support condition on a factorial valuation. It is not a conjectural identification between an additive cellular automaton and Frobenius descent across places.
