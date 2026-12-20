# The even-clock obstruction occurs at the actual double-carry gate

[Euler's two-position obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80c0b0a52988c0f14cdac10fb0c194352a2bf8e2/research/euler-project11-even-stabilizer-complement-obstruction.md) used an allowed downset that need not arise from a degree cutoff. It occurs in a natural cutoff: the **pure shared-bit block at the first double-carry gate** for every even field degree g≥4. The obstruction is present on the named chains for every even-order rotation clock. On the clock-invariant reads it is visible exactly when that clock's order is **2 modulo 4**.

## The actual downset

Write g=2h and q=2^g. At the [degree q+2^h gate](https://github.com/eliottcassidy2000/math/blob/6b3303709facefe36b53f2201c074f514e15e8a2/research/project11-hyperbola-first-double-carry-quadratic.md), the pure block contains exactly the empty face e, all g singleton faces v_i, and the h opposite pairs c_i={i,i+h} (indices modulo g, with c_(i+h)=c_i). Indeed these and only these pairs have maximal rotated double-mask degree ≤q+2^h, and no third common bit can be present there.

Let τ rotate positions by one. Augmented boundary ∂ and complement difference D=T₁−1 agree on vertices, sending each v_i to e. On the opposite pairs,

    ∂c_i=v_i+v_(i+h),     Dc_i=v_i+v_(i+h)+e.

In particular the full named problem is not only a filtered rank computation.

## No equivariant lift for any even-order clock

Let H=⟨τ^d⟩ with d|g. If H has even order, it contains the half-turn ρ=τ^h. A linear map commuting with H must preserve the fixed space of ρ and the image of 1+ρ. In this block the latter image P is spanned by the pair sums p_i=v_i+v_(i+h). On the half-turn-fixed chains, ∂ has image exactly P, while D has image span(p_i+e). The latter is a distinct graph over P: e is outside P. The two images cannot be carried to each other by a map preserving P. Thus no H-equivariant conjugator exists on these named chains, triangular or otherwise. For odd-order H the earlier [averaged conjugator](https://github.com/eliottcassidy2000/math/blob/fa3eb33add616103d627fef9310989f9f06fffb9/research/project11-hyperbola-complement-filtered-simplicial-homology.md) does apply. This gives an exact iff at a real degree gate, on the marked pure block.

## The invariant read can still agree after forgetting the half-turn

Let d be as above, and M=g/d be the order of H. The vertex orbit sums V_i are indexed mod d and have length M. The pair orbit sums are indexed mod gcd(d,h), each of length h/gcd(d,h).

* If M is odd, d∤h and d is even. Each pair orbit maps under ∂ to V_i+V_(i+d/2); under D add e, since the pair orbit length is odd. Both maps take each vertex orbit sum to e. The ranks and images therefore agree, of rank d/2+1.
* If M is divisible by four, d|h and each pair orbit has even length M/2, so D and ∂ are **identical on invariant chains**, of rank d. Nevertheless the named conjugacy is impossible by the half-turn test.
* If M≡2 mod 4, d|h and the pair orbit length M/2 is odd. All invariant vertex sums have zero boundary. Each pair orbit maps under ∂ to V_i and under D to V_i+e. Both ranks are d, but the invariant images differ. The full H-norm image in this block is span(V_i), since vertex orbits have trivial stabilizer and pair/empty orbits have even stabilizer. Its projection to invariant D-homology has dimension one, while it is killed in invariant ∂-homology.

For the full rotation clock, this last effect appears exactly at g≡2 mod 4 (already F64), and full-clock reads agree on this block at g≡0 mod 4 (already F16). The calculation identifies the named residue lost under a coarse rotation read: equality of invariant ranks, or even of the invariant differentials, need not lift through a marked half-turn.

Scope: the empty-exclusive block at the first double-carry cutoff, not arbitrary even cutoffs or integral descent.
