# Minimal full-valuation bank after a common CRT clock

Ordered session 185/223 · directory 000144 (manifest-only scope). Independent arithmetic result following sessions 141–143; no claim about multiplication circuit complexity.

Fix a positive integer D. Unknown u≥1; the observation at an odd prime p is the full Mersenne valuation V_p=v_p(2^(Du)−1). The task is to read min(A_ℓ,v_ℓ(u)) for each ℓ in a finite prime set T, A_ℓ≥1. Call ℓ activated if ℓ is odd and ord_ℓ(2) divides D. For ℓ=2 never call it activated.

**The exact optimal fixed bank size is**
Σ_{ℓ activated} 1 + Σ_{ℓ not activated} A_ℓ.
This theorem also allows arbitrarily large named primes, not just primes at the chosen cutoff.

Upper bound: at an activated ℓ, the single mark V_ℓ reads the entire exponent v_ℓ(u) since lifting the exponent yields V_ℓ=a_ℓ+v_ℓ(D)+v_ℓ(u), where a_ℓ=v_ℓ(2^ord_ℓ(2)−1). For an unactivated ℓ and each j=1,...,A_ℓ, use a primitive prime p of order ℓ^(v_ℓ(D)+j), supplied by Zsigmondy. Its presence is precisely v_ℓ(u)≥j. No collisions between these marks and direct activated marks: direct marks have effective order 1; threshold marks have effective order ℓ^j. Distinct thresholds entail distinct effective orders.

Lower bound: compare u=ℓ^j with u'=ℓ^(j−1). A differing prime mark p either has differing presence, in which case e_p=ord_p(2)/gcd(ord_p(2),D) must equal ℓ^j, or has nonzero values at both points, in which case p=ℓ by the valuation formula. This second possibility requires activation, since ord_ℓ(2) is coprime to ℓ. Hence an unactivated coordinate forces one distinct effective-order mark per threshold; an activated coordinate needs at least one, which is either its own activated prime or a mark of that coordinate's effective prime-power order. No mark can satisfy necessities of two different coordinates. This proves the sum.

Example D=180 from 141 activates 3,5,7,13,19,31 simultaneously. The prime 127 is not yet activated (its order is 7), but multiplying D by 7 activates it. If T={2,3,5,7,13,19,31,127} and each A=4, the bank falls from 32 at D=1 to 14 at D=180, then 11 at D=1260. The gain is exactly three marks per newly activated odd prime. This is not the same as presence-only independence: setting the common CRT baseline changes the physical reading budget.

Roots: old one-to-two tournament matrix tilings, marked CRT signed-wall repairs and Smith Ferrers height vs width, now united by the same activation law. The 3-adic/5-adic valuations of D also encode the previous 144-ratio echo from joint marks. The law provides a test of what information is lost by forgetting the common base, without claiming any absolute-shtuka existence or Fermat compositeness theorem.

Primary input: Zsigmondy (1892), https://zenodo.org/records/2131326.