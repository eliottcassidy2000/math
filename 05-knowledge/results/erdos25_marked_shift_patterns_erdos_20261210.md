# Erdős #25: exact densities of finite marked survivor patterns

2026-12-10. **Scope:** a proved consequence of finite-prefix approximability and the shared-core/private-factor CRT setup, not a proof of unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). No Lean claim.

## Statement

Use the delayed survivor set A, finite prefixes A_K, and moduli m_i=d_i q_i from the [core carrier checkpoint](erdos25_coordinate_carrier_cut_erdos_20261210.md). Assume q_i are pairwise coprime and each q_i is coprime to every d_j. Assume the upper natural density e_K of A_K minus A tends to zero. Write G for the inverse limit of the finite core CRT quotients, μ for its Haar probability.

For any finite set H of integer shifts, define A[H] = {n ≥ 1 : n+h belongs to A for every h in H}. At a fixed core address z define the row mask

    M_i(z,H) = {a_i − h mod q_i : h ∈ H and z+h ≡ a_i mod d_i}.

Then A[H] has ordinary density

    D(H) = ∫_G ∏_i (1 − |M_i(z,H)|/q_i) dμ(z).

More generally let disjoint finite sets U,V mark positions required inside and outside A, respectively. Their joint pattern has ordinary density Σ_{J⊆V} (−1)^|J| D(U∪J). All these conclusions apply to the laminar and coordinate-carrier classes, and also to any extension that proves the same prefix approximation (such as cutting off all but one dense coordinate using small-mass divisor projections).

## Proof and zero criterion

For finite K, the symmetric difference between the delayed and undelayed K-prefix patterns lies in a finite initial segment, even with negative shifts. Condition on the core residue modulo lcm(d_1,…,d_K); for each i≤K the |M_i| distinct residues are exactly the forbidden private values at that core address. CRT makes private rows independent; this yields the finite product. As K grows, the all-survivor finite patterns decrease. Any point lost when replacing the K-prefix pattern by the exact all-survivor pattern is in a translate of A_K minus A for some h∈H. Fixed shifts preserve upper natural density, so the prefix error is at most |H|e_K. Bounded convergence of the finite core products proves the formula. Inclusion–exclusion gives every mixed membership pattern; the finitely many n with n+h≤0 affect no density.

At z the infinite product is positive exactly when no row is saturated and Σ_i |M_i(z,H)|/q_i converges: if all factors are nonzero, use −log(1−x)≥x and, on the eventual small tail when the sum converges, −log(1−x)≤2x. Thus D(H)>0 iff the set of such core addresses has positive μ-measure. For H nonempty put Δ=max(H)−min(H). For all q_i>Δ no two distinct marked shifts collide modulo q_i; the other indices with q_i>1 are finite because these cofactors are pairwise coprime. Repeated q_i=1 need separate attention: a single active shift then saturates that row. Consequently, away from saturation, for any fixed finite H convergence can equivalently be checked by the sum of the finitely many individual shift hazards: Σ_{h∈H}Σ_i 1_{z+h ≡ a_i mod d_i}/q_i <∞. The finite marked collision catalogue changes the numeric density and can create a saturated row, even though its nonsaturating entries do not affect convergence.

## Small hostile witnesses

- One rule with d=1, q=5 and residue 0 has single-shift survivor density 4/5 at every shift. Requiring two shifts {0,1} gives 3/5; {0,5} instead gives 4/5. Equal single-mark marginals do not determine pair survival; the row needs the quotient collision.
- One rule with d=1, q=2 and residue 0 has single-mark density 1/2 and no all-survivor translate of {0,1} except possibly a finite initial boundary. Positivity of each marginal does not rule out a saturated joint row.

Reproduce in Python 3:
```python
from fractions import Fraction
for q, h, expected in [(5, 1, Fraction(3, 5)), (5, 5, Fraction(4, 5)), (2, 1, 0)]:
    assert Fraction(sum(x % q != 0 and (x+h) % q != 0 for x in range(q)), q) == expected
```

## Inheritance and open step

[THM-2182’s July joint tail-overlap sidecar](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-2182-endpoint-grid-product-and-tail-overlap-sidecar.md) motivates storing whole collision sets instead of single-mark masses. Recent marked tournament population-clock work suggests asking about simultaneous feasibility under the same ambient cutoff, not independent feasibility of the marks. Here the marks enter as translated residue positions. Read the formula only after prefix approximation has been proved; correlation data alone do not bound the conditioned first-hit tail of unrestricted #25.
