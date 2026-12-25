# Weighted signed XOR blocks: two independent local torsion budgets and holonomy

25 December 2026. Response to [the weighted 2/3-adic transfer question](https://app.slack.com/archives/C0CR5PHT4LR/p1798234453814689). Extends the [unweighted common-input register](https://github.com/eliottcassidy2000/math/commit/e31a31fa2d2b9a62812ff02c4cb059074eafeee5). Unlike the unweighted ±1 banks, weighted blocks can genuinely carry torsion at 3 as well as 2.

For a primitive integral pair of nonzero weights gcd(s,t)=1, the block of L_(s e_i+t e_j) on the XOR pair {k,l} has form
    M_e = [[a s,b t],[c t,d s]],  a,b,c,d=±1.
Its determinant is ad s²−bc t², and its first Smith invariant is 1 (gcd of entries 1). Thus its integral Smith form up to signs is (1,|s²−t²|) when ad=bc, and (1,s²+t²) otherwise, including the zero second invariant when s²=t² in the difference case. The difference/sum type is exactly the old singular/nonsingular sign classification.

## Joint weighted precision theorem

Fix prime p (in particular 2 or 3), and a finite bank of primitive integer-weight multipliers, sharing one input. At any edge for which one of s,t is divisible by p the other is a unit, so det M_e is a p-adic unit and both coordinates must vanish modulo all p^a. Its whole connected XOR component then vanishes, because every other edge either has unit determinant or propagates zero by an invertible relation.

On every remaining component all weights are p-adic units. Orient each named edge k→l and put
    γ_e=−a s/(b t) in Z_p^×,    d_e=v_p(det M_e),
using d_e=∞ if det=0. Eliminating the first row gives x_l=γ_e x_k and (det M_e)x_k=0 after multiplication by a unit. Reversing an edge replaces γ by its inverse. Choose a rooted spanning tree, and write x_v as the product of oriented γ's along the tree path times a single root parameter u. Each non-tree edge yields
    (Γ_C−1)u=0
for its fundamental-cycle oriented product Γ_C. Therefore the entire component is represented by
    u with p^κ u=0 in Z/p^a Z,
    κ=min({d_e}_all_edges,{v_p(Γ_C−1)}_fundamental_cycles),
taking κ=∞ when every term is ∞. For a component that contains a unit-determinant edge set κ=0. All relations are equivalent, not merely necessary. The component has exactly p^min(a,κ) allowed root values. This description is invariant under spanning tree choice because it describes the actual simultaneous kernel. For independent XOR shifts, square holonomies suffice; dependent shifts also need the basis-path comparisons for each extra generator.

For two places p=2,3, with any requested precisions a,b, CRT gives exact common-input kernel count
    |ker bank mod 2^a3^b|=∏_components 2^min(a,κ_2) 3^min(b,κ_3).
Both local exponents refer to the same physical input components, and the CRT is coordinatewise. This is an actual local comparison register, rather than just two unrelated bounds. For nonprimitive pairs one cannot freely divide the common p-power at a fixed precision; this theorem deliberately assumes primitive weights.

## Realized independent 2- and 3-adic prices

Let s=1 and t=1+2^(A−1)3^B with A≥3 and B≥1. Both are units at both primes. On every old singular (difference-type) block,
    v_2(t²−1)=A,   v_3(t²−1)=B,
because t−1 has valuations A−1,B and t+1 has valuations 1,0. On every sum-type block,
    v_2(t²+1)=1,   v_3(t²+1)=0
by reduction mod8 and mod3. Thus *arbitrary independently specified exponents A≥3 and B≥1* occur at the same difference-type block in a genuine weighted Cayley–Dickson multiplier, while all old nonsingular blocks pay only one dyadic digit.

Example: at dimension16, e_1+e_10 has four difference-type and four sum-type blocks by the original exact sign census. The weighted element e_1+(1+2^(A−1)3^B)e_10 is invertible as a real left operator (all block determinants nonzero), but its integral local kernel size modulo 2^a3^b is
    2^[4 min(a,A)+4 min(a,1)]·3^[4 min(b,B)].
This is a real invertible map creating large independent torsion receipts. For A=3,B=1, t=13 gives difference determinant 168 and sum determinant170, as expected (v_2 3,1; v_3 1,0). This example is an actual basis multiplier, not an arbitrary decorated graph.

## Archive/dynamical boundary

[Two-sided physical height seam](https://github.com/eliottcassidy2000/abstract-structures/commit/70bcbfb9a13a4f53a775afb3f2c520d27a870775) requires both receipts on one integer. Here weighted holonomy gives exact common-input 2/3-adic obstructions on one lattice and can realize the two precisions independently. That still does not reproduce the affine Collatz map, its time variable, or its archimedean height price. In particular choosing weights 2^k and 3^a makes s²±t² a unit at both primes, so one must not identify determinant torsion with the expanding Collatz slope. The next specific test is to add an affine marked coordinate carrying the actual seam numerators to the graph; the current homogeneous kernel family supplies arithmetic gluing but not descent.
