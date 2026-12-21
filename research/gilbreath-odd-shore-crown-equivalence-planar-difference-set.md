# Odd-shore crown rigidity is actually the planar difference-set condition

Extend the [universal doubling rigidity](https://github.com/eliottcassidy2000/math/blob/428093b959aa71aa1a85056338f54a7caba5967e/research/gilbreath-crown-five-shore-frobenius-moment-obstruction.md). Let G be a finite odd abelian group, |A|=a odd≥3, and A,B disjoint binary with
    A^- B=(a−1)(J−1).
Put C=G∖B. Then A⊂C and A^- C=J+(a−1)[0]. Center by division by a; the Fourier orbit argument proves 2A=A,2C=C. In particular all nonzero differences c−a occur **exactly once**.

**Theorem: C=A.** This is an elementary consequence of uniqueness and doubling, not another quotient sieve.
1. Zero cannot belong to A. Otherwise for any nonzero a∈A the same nonzero difference occurs as a−0 and 2a−a. Both use actual sites of A⊂C, contradicting uniqueness.
2. For any nonzero y∈C, use the exact convolution to write y=x−a with x∈C,a∈A. Then x−2a=y−a. Both representations are of the required form (2a∈A), and they are distinct because a≠0. Hence their common value must be zero; all nonzero differences are unique. Therefore y=a∈A.
3. Zero cannot belong to C either: otherwise for nonzero a∈A the difference 0−a=a−2a is nonzero and repeated.

Thus the complementary shore is precisely A, not a larger hidden section. Augmentation now forces N=a²−a+1. The identity becomes A^-A=J+(a−1)[0], so A is a planar difference set with numerical multiplier 2 (in centered form). Conversely any such difference set gives the original crown by taking B=G∖A; no further conditions are needed for the crown. In fact any odd-size planar difference set in an odd group automatically satisfies the same Frobenius argument, hence is centered doubling-invariant if it exists: mod2 + finite character-orbit norm equality force this directly.

Consequences:
- all prior orbit/quotient obstructions with |C|>a are now explained by the same one-line uniqueness mechanism, not separate arithmetic accidents;
- a=3,5,9,17 force N=7,21,73,273, exactly the known Singer parameters of orders 2,4,8,16;
- a=7,11,13,15 would force N=43,111,157,211; the earlier candidate sieves lacked these orders, so their impossibility follows even earlier;
- the crown problem at odd a is precisely the abelian planar difference-set existence question of even plane order a−1. It is not by itself a proof of the prime-power conjecture or of infinite Gilbreath. The hard remaining question is which even orders admit such a regular abelian plane.

This identifies the correct global object behind the finite seam identities: an exact 1-design of differences, rather than a larger rectangular cover with matching aggregate moments.
