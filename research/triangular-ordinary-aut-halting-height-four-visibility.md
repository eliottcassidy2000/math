# A two-mark ordinary Aut halting clock with heights one versus four

Combine the [mixed ramified finite height-four theorem](https://github.com/eliottcassidy2000/math/blob/777b4e9e8d2648110514b0a14faf3b5141c3baa8/research/euler-triangular-mixed-exponent-one-exact-height-four.md) with the [delayed two-generator construction](https://github.com/eliottcassidy2000/math/blob/6e9f590ca5f8508bd8213282045818de0abcfd42/research/hadamard-triangular-halt-height-one-versus-two-by-adding-one-prime.md). This gives a uniform word-problem family whose ordinary canonical automorphism tower has height **one if the machine never halts, four if it halts**. A choice of extra primes can make a canonical automorphism index record the exact halt time. The nonhalting seed is infinite, so this does not solve the finite-table compiler.

## Construction and the first possible read

Write O=Z[ζ₆] and A_R=R_add⋊⟨ζ₆⟩ with the supplied marks a=translation by 1, b=multiplication by ζ₆. Fix a computable strictly increasing unbounded sequence f(s)≥2. Until a halt, stage s uses modulus 2^f(s). If the first halt is at time T, freeze at
```
m_T = 3·2^f(T)               (simple version),
m_T = 3·2^f(T)·p₁···p_T      (halt-time register),
```
where the p_i are distinct primes greater than 3. All earlier dyadic moduli divide the frozen one, so reductions still give a coherent inverse system. The marked subgroup is A_O in the infinite branch and A_(O/m_T) in the halted branch. The latter has exactly one factor of 3 and a nontrivial prime-to-3 factor, so its ordinary height is four. In the register version it has T+2 distinct prime factors; the index from the first ordinary Aut rung to the second is then exactly 2^(T+1). Thus the halt time is literally an ordinary tower index, not an externally declared stop rule.

For each integer m>1, the **shortest word** distinguishing A_O from A_(O/m) on these marks has length exactly m: the witness is a^m. For a shorter word, the common rotation component is preserved, and its translation is a sum of at most L signed Eisenstein units. Its hexagonal norm is ≤L; every nonzero element of mO has hexagonal norm ≥m. This proves equality and also gives a uniform word algorithm: simulate only up to a stage S with 2^f(S)>L; a later halt cannot change the answer for a word of length L. The clock has no additional hidden computational advice.

For the simple version, a straight-line word using binary multiplication and free inverses has first distinguishing cost **exactly f(T)+2 multiplication gates**. With g multiplication gates its expanded word has length at most 2^g, giving the lower bound ceil(log₂(3·2^f(T)))=f(T)+2. Two gates make a³ and f(T) doublings make a^(m_T). This quantifies a resource distinction: the raw word needs all m_T letters, whereas the compressed test pays only the number of marked doublings. It does not give a uniform a priori bound on halt time.

## Infinite branch and a height-three obstruction specific to this family

For A_O the translations are characteristic, since ζ₆−1 is a unit and the derived subgroup equals O_add. Its first automorphism group is O_add⋊(O^×⋊⟨κ⟩), where κ is conjugation; any cocycle is principal by normalizing the value at ζ₆ using the unit ζ₆−1. In the first rung the second derived subgroup is (ζ₆²−1)O, of finite index in the translations. Its centralizer recovers the translations. The linear normalizer preserves the derived order-three rotation of O^×⋊⟨κ⟩ and is just the same unit-and-conjugation group (an additive automorphism intertwining that rotation is a multiplier, or a multiplier followed by conjugation). For the cocycle calculation normalize on the normal C₆ and use that its fixed space is zero. This shows the first rung is complete and the seed is not.

Among the classified rational-modulus triangular seeds, **height three occurs only at m=3**. Thus a uniform marked word-problem compiler in this restricted family cannot encode an undecidable branch by height three: it can check whether the actual group is the bounded-order group A_(O/3), for instance by constructing its generated ball until the ball is closed or exceeds order 54. This latter test works even if the supplied generating pair could be changed. It does not rule out height-three encodings in a richer family.

The construction uses a coherent marked CRT lift, the mixed ramified seam that survives one extra rung, and the six-phase Eisenstein word metric. The two measurement budgets (raw and compressed words) should not be substituted for one another.
