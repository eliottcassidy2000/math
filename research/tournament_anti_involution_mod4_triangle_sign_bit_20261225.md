# Mod-four anti-involution quotient: one triangle sign bit, and unavoidable information loss
2026-12-25. Extends Shannon's [canonical anti-involution quotient and odd-pack parity](https://github.com/eliottcassidy2000/each-problem/commit/cb619b4ee0a9b0849592c95380db324236f295c9). Answers a specific next-layer information question, not a tournament maximization result.

Let T have paired anti-involution orbits, and canonical quotient Q. In each orbit use the unique sign convention + beats − along the internal arc. For each Q arc i→j the allowed physical i→j edges fix exactly one source sign; define ε_ij=+1 if the winning vertex in pair i is +, −1 otherwise. This labels each unordered pair of orbit vertices by one bit. This is a canonical gauge relative to a chosen anti-involution. Let d_i=outdeg_Q(i), l_i=number of negative labels among these d_i outgoing arcs.

## 1. The length-resolved triangle coefficient mod 4
Let c3(T) count directed triangles, s_v=outdeg(v)−indeg(v). The elementary score identity is
c3(T)=n(n²−1)/24−Σ_v s_v²/8,
since transitive triples are counted by their unique source as Σ binom(outdeg(v),2).
At even n=2m, opposite scores in each pair are ±s_i, with
s_i=1+2d_i−4l_i.
Indeed each source-forced win/loss contributes ±2 to the + row, each target-forced pair contributes 0, and the internal pair arc contributes +1. Let T₀ be the all-positive labeling for the same Q. Then exactly
c3(T)−c3(T₀)=2Σ_i l_i(1+2d_i)−4Σ_i l_i².
In particular
**c3(T)≡c3(T₀)+2Σ_i l_i (mod 4).**
So the length-resolved triangle count detects precisely the parity of the number of negative forced signs, invisible mod2. It is independent of how those signs are distributed. In an arbitrary sign convention it is the parity of disagreements with the within-pair arc, so invariant under flipping the sign names of one pair.

At odd n=2m+1 there is one root. Its score is 0, and each + score is
s_i=1+η_i+2d_i−4l_i,
where η_i∈{−1,+1} is the + vertex's net arc toward the root, prescribed by the cyclic-triangle flag E together with the + beats − gauge. Here 1+η_i+2d_i is even. Therefore the same difference identity is divisible by four for every labeling:
**c3(T)≡c3(T₀) (mod 4) at odd order, with Q and E held fixed.**
Thus one fixed vertex is exactly enough to suppress this next triangle bit. This statement concerns the *length-resolved* triangle coefficient, not the coefficient of z in the ordinary odd-cycle packing polynomial (that one pools all odd cycle lengths).

## 2. Even the entire ordinary mod4 pack polynomial cannot reconstruct the signs
Take Q to be a labeled transitive tournament of order m≥3, hence rigid. Every one of its binom(m,2) source-sign bits is free when constructing T, after the within-pair gauge is fixed. These 2^binom(m,2) models give pairwise nonisomorphic T. Indeed any isomorphism of two lifts sends the chosen anti-involution to an anti-involution of the target; conjugate it by a target automorphism to align the chosen one (Shannon's odd-order automorphism argument). It then induces an automorphism of Q, hence fixes each pair, and the internal arc gauge forces + to + and − to −. Consequently all forced signs agree. This counts isomorphism classes, not just different presentations of one tournament.

But mod2 fixes the entire pack polynomial via P_Q(z²), and the constant term is always one. Its degree is ≤floor(2m/3), so fixing its mod2 image leaves at most 2^floor(2m/3) distinct mod4 polynomials among these lifts. Some mod4 fiber therefore contains ≥2^(binom(m,2)−floor(2m/3)) nonisomorphic lifts for this one quotient. In fact any fixed finite modulus 2^r leaves at most 2^((r−1)floor(2m/3)) possibilities, losing quadratically many sign bits as m grows. The statement still holds with a fixed root flag E at odd order, replacing 2m by 2m+1.

The exact integer triangle relation above recovers one gauge-invariant bit at even order, while the whole mod4 pack polynomial retains too little information for a full reconstruction. This is a limitation of an unmarked scalar observer, not of paired geometry itself. The next useful register is a per-support length-resolved triangle bank, rather than another aggregate coefficient.

## Archive lenses
[Dyadic clamping bits and rooted metagraph](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/agents/broadcast/MSG-1164-from-kind-pasteur-2026-06-19-kps-s16-the-dyadic-1-tower-1.md), [signed line-graph path code](https://github.com/eliottcassidy2000/math/commit/889ee9c3b3a598da84a058d460949825ac448ff0), and [circular Gram carries](https://github.com/eliottcassidy2000/math/commit/97845f68e26ebf895bb1a5b615d2c84af6c6f516). The exact fixed-root parity drop offers a literal discrete two-sheet comparison, but is not a global geometric shtuka construction.
