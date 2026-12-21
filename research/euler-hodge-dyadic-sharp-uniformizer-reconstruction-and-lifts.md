# Dyadic quadratic reconstruction at five or seven uniformizer digits

This is the quadratic analogue of the [wild cubic reconstruction and false lift cutoff](gauss-hodge-wild-cubic-field-identification-and-false-lift-cutoff.md), and extends [the even-precision dyadic lift calculation](euler-hodge-dyadic-half-digit-automorphism-lifts.md) to every starting depth. Use O=Z₂[t], t²=d, d∈{−1,3,2,−2,10,−10}. Normalize v(π)=1 and write Δ=v(2t), the different exponent: Δ=2 for odd radicands and Δ=3 for even ones.

**Field reconstruction:** five uniformizer digits suffice in the odd class and seven in the even class, and both are sharp. The two classes themselves are already distinct at depth four. Thus mod 16 suffices uniformly, but the sharp uniformizer cutoff is seven rather than eight.

**False automorphisms:** at any N>2Δ, the image of the automorphisms of O/π^(N+r) in those of O/π^N is exactly
```
t ↦ ±t + z,   z∈π^max(N−Δ+r,0) O mod π^N O.
```
The two sign families are disjoint. The image has 2^(1+max(Δ−r,0)) elements, so exactly Δ finer uniformizer digits are needed to remove all false automorphisms, also when N is odd.

Proof: for a root candidate y in the same field, factor y²−d=(y−t)(y+t). The two genuine roots have separation Δ. If v(y²−d)>2Δ, exactly one root has distance valuation >Δ, and the other factor has valuation Δ. Thus the solutions modulo π^M, M>2Δ, are exactly the disjoint balls ±t+π^(M−Δ)O. Every solution yields an automorphism: its induced image of the uniformizer (t for even d and t−1 for odd d) has valuation one, so it surjects on the residue field and every successive uniformizer layer. Reducing these balls from M=N+r proves the exact lift formula.

For reconstruction between different fields, lift the image of the marked root in the target ring to y in the target field. In a separable closure containing both, continue the valuation normalized by v(2)=2. The same factorization and comparison show that y is strictly closer to one root than that root is to its other conjugate whenever N>2Δ. Krasner's lemma puts the source field inside the target, hence the two quadratic fields agree. One can also see this directly in degree two: if the target does not contain t, the nontrivial automorphism of target(t)/target fixes y, swaps t and −t, and preserves the valuation, contradicting uniqueness of the closer root.

Sharpness: at depth four the two odd fields coincide because their equations agree mod 4 and π⁴O=4O. At depth six the distinct even fields with d=2,10 coincide mod 8 and π⁶O=8O. Both classes satisfy 2=π² modulo π³, so depth three does not distinguish them. At depth four, the odd case satisfies v(2+π²)=3 while changing a uniformizer by O(π²) does not affect its square mod π⁴. In the even case 2+π² is zero mod π⁴ for every uniformizer. This separates the two classes at depth four.

These are intrinsic truncated coefficient rings and their lifts, not an assertion about a geometric cycle lattice.
