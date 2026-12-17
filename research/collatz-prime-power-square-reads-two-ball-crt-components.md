# At prime powers the linked Pell square fibers are still binary components

The [prime-power fiber count](https://github.com/eliottcassidy2000/math/blob/88c4913da79d0c3353d7d8689d4f48b115fa41af/research/hardy-collatz-pell-square-shadow-all-prime-power-fibers.md) shows that a square reading may have more than two **labels** modulo the full clock. The [whole-bank mod-p argument](https://github.com/eliottcassidy2000/math/blob/0dd2343d9ff6aef93cb093ab086a7c0daf2f31b6/research/collatz-pell-bank-global-reflection-aliases.md) needs two labels. The missing connection is that a prime-power fiber still has **one or two congruence classes of one common precision**, so the component test survives unchanged after reducing only that reading's address modulus. The erased high digits must be counted separately.

Use the source notation m=ord(V mod p), s=v_p(V^m−1), r when a reflection is present, A the output precision, and P=p^max(0,A−s). For an exact observed value, reject an empty fiber and choose any representative e₀ in a nonempty fiber. Its full clock is mP. The following list describes the entire fiber by one or two classes modulo an effective modulus D dividing mP.

- With no mod-p reflection, the sole class is e₀ mod mP.
- If the reflection does not lift (r<s) and A≤r, use its one or two base phases, modulo m. If A>r and e₀ is not in a fixed base phase, retain the single class mod mP. In a fixed base phase the sole class has effective modulus m·p^max(0,A−s−r).
- For a liftable reflection at a nonfixed base phase, use e₀ and c−e₀ mod mP, with the profinite center c reduced there.
- For a liftable reflection at a fixed base phase write e=a+mk and center that phase at k_*. Put b=max(0,A−2s) and ν=v_p(k₀−k_*). If 2ν≥b, the fiber is the **one** ball k≡k_* mod p^ceil(b/2). If 2ν<b, the fiber is the **two** balls k≡k_*±(k₀−k_*) mod p^(b−ν). In either case multiply the effective k-modulus by m for the exponent modulus D.

The last bullet is the only new fiber issue. It is the exact split of z²≡z₀² mod p^b for odd p. In the first case the residue is zero and the valuation of z is at least ceil(b/2). Otherwise z necessarily has valuation ν. After dividing by p^ν, its unit must equal one of ±z₀/p^ν mod p^(b−2ν), since the two linear factors are coprime at p once one is divisible. Lifting back gives p^(b−ν), the same depth on both branches. All the other bullets are the valuation comparisons in the local source.

## Joint count, including lane marks

Append any required lane e≡u mod d as a singleton row of effective modulus d. Set L= lcm of all effective moduli including d, and M=lcm of all full clocks and d. Project each row against a maximal representative on each rational prime-power coordinate, exactly as in the mod-p graph. A two-point row still projects either constantly or injectively. Therefore all the comparisons are pins, signed equalities, or impossibilities. If consistent with c unpinned components there are exactly 2^c addresses modulo L, each with M/L lifts to the full common period. The total is **2^c M/L**. One bit per free component identifies the reduced address, but does not identify an arbitrary high digit in its M/L lifts. A lane can remove a component without restoring every lost digit.

## Concrete terminal-prime check

The [terminal-prime census](https://github.com/eliottcassidy2000/math/blob/fc1e1e34ebf717bad9ba729cbf456eaef664e389/research/collatz-width84-linked-lane-census-13121-one-square.md) supplies p=13121, m=6561, s=1, and the mod-p center 1021. In the full fixed base phase a centered-zero report at A=5 has b=3 and D=m·p², although its full clock is m·p⁴. It is one address modulo D and has p² labels in the full clock. A centered unit report at that depth instead gives two classes mod m·p³, with p labels per class. Both examples are **outside** the actual e≡1 mod 3 veto lane: 2e≡1021 mod 6561 implies e≡2 mod 3. These examples show why neither raw-value multiplicity nor a bare reflection count suffices for linked higher-precision reads.

The result is for exact numerical reports. A predicate accepting a union of many different square values need not produce two classes and is not covered. This compresses exact CRT checks; it does not extend the width-84 exclusion or prove Collatz descent.
