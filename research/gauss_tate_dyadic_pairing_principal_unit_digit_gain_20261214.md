# At residue characteristic 2, the unmarked pairing buys up to two principal-unit digits

Combine [Weil's finite moving-line theorem](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c) with the [hybrid tame/wild reconstruction](https://github.com/eliottcassidy2000/math/commit/28cf4ab3af2dcd9eb6fbc59438a6c08b4d8251aa). Over ℚ₂ write q=2^m (−1)^ε 5^b, b∈ℤ₂, and put t=v₂(m). Keep all tame modules and add the full unmarked geometric Galois action at level 2^k. The sign ε is recovered at every k≥1. Thickness is recovered at depth t+1, sharply without a supplied bound. At any k>t the exact precision on b is:
```
paired:    min(k, max(3,k−t)+v₂(b)) digits;
unpaired:  min(k,       k−t +v₂(b)) digits.
```
Read v₂(0)=∞. For a mixed protocol, the thickness statement does not require pairings at either sector.

**Finite mobile line, unpaired case.** Over R=ℤ/2^k write a full intertwiner [[a,b₀],[c,d]] with unit determinant δ. The three annihilator equations c(χ−1)=cκ=cκ′=0 and equation aκ−dκ′=(χ−1)b₀ are the same as in Weil's paired proof. Multiplying by a gives a²κ−δκ′=(χ−1)ab₀. If a is a unit this is a common unit rescaling. If a is not a unit, c is a unit by invertibility, so χ=1 and both cocycles are trivial; the identity suffices. Conversely a prescribed unit rescaling of the Kummer class is realized by an upper triangular comparison. Thus the line's mobility does not enlarge unpaired collisions either.

**Apply the unit groups.** The 2^k-Kummer class has coordinates (m mod 2^k, ε mod 2, b mod 2^k) by ℚ₂×=2^ℤ×{±1}×5^ℤ₂. Every unit multiplier is odd and therefore fixes ε. The entire tame family forces v₂(m) to be the only missing thickness coordinate, or just that coordinate subject to a parity if paired. When k>t the wild coordinate reveals its exact valuation. For every k≤t, replacing m by 4m with the same unit gives identical wild classes and identical paired tame data, proving sharpness. Now hold m fixed. The unit multiplier fixing m must be 1 modulo 2^(k−t). With pairing it must additionally be a square; all odd unit squares are congruent to 1 mod 8, and every unit congruent to 1 mod 8 is a square modulo 2^k. Thus the intersection is exactly 1 modulo 2^max(3,k−t), truncated at k. Multiplying b by these two groups gives precisely the displayed residues, not just necessary congruences.

For example at t≥2, k=t+1 and b odd, the pairing buys two digits of precision (three versus one). Once k−t≥3, there is no pairing gain. This is a local orbit statement, not a global height bound.
