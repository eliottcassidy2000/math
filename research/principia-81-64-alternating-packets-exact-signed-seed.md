# Principia's signed 81/64 map: the exact alternating-packet receipt

In [Principia's public zero-trace subsystem](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), take F(x)=(81x+d)/64, with d=0,+1,-1 at residues 0,15,49 modulo 64. Fix a word w of length p, with carry D=Σ_i d_i 81^(p−1−i)64^i. Compare q copies of w to q blocks w,−w,w,−w,…, starting with w in either case. For the alternating scheme the exact seed class is

    (81^p+64^p)x + D ≡ 0 mod 64^(pq).

For the ordinary scheme it is (81^p−64^p)x+D ≡ 0 in the same modulus. Each specifies exactly one residue, not just a necessary height bound. Indeed every signed word uniquely specifies its seed residue by solving the integrality congruence one digit at a time (the three possible digits have distinct residues modulo 64). For alternating blocks, x_(j+1)=(81^p x_j+(-1)^j D)/64^p. On putting B=81^p+64^p, one gets

    B x_j+(-1)^jD=(81/64)^(pj)(Bx+D).

This proves necessity, and uniqueness of the phase class gives sufficiency. The repeated case follows by the same calculation with a constant rather than alternating translation. For positive x, Bx+D>0 since |D|≤(81^p−64^p)/17<B/17. Thus alternating repetition forces x≥64^(pq)/B−1/17. This reads the growing block and the sign without replacing the physical packet by an unsigned packet of twice the length.

If w is nonzero and i is its first active digit, its carry has v₂(D)=6i. Subtract the two seed formulas, using odd denominators. For q≥2 the seed residues differ with exact valuation 6(p+i)+1. So they share their first p+i dyadic digits in radix 64, plus one binary bit, but are always distinct before the second packet ends. This also recovers the opposite-sign bit in [Shannon's two-ended address pressure](https://github.com/eliottcassidy2000/math/blob/423b60e8e906a93310f8b5bcf156c23aceffc922/research/shannon-principia-zero-trace-two-ended-address-pressure.md) from a quotient of two affine fixed-point denominators.

Three archive lenses:
- [Aliquot 20's signed half-clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_period20_mathieu_hexads_signed_mod19_20261209.md) separates a half-return acting by +1 from one acting by −1. Here that distinction literally selects the minus versus plus in the denominator.
- [The 8/9 square-sum port lift](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/squaresum_15_endpoints_and_343_phase_lift_20261209.md) retains a lift that the coarse phase quotient forgets. Here the two seed classes agree in a long initial phase chart, and the signed carry reads exactly where the lifts split.
- [The reset-2 frieze](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/frieze_collatz_reset2_20261007.md) insists that shortcuts retain the legal seed guard. Here the affine identity alone gives necessity; recovering the unique radix-64 address supplies the guard in the reverse direction.

This controls a specified repeated-word class in the partial subsystem. It neither forces such a word on a hypothetical infinite orbit nor bounds all residence lengths.
