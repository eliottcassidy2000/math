# Antipodal ties on twice an odd prime square: complete skew-rank spectrum

Extend the [twice-prime sheet calculation](https://github.com/eliottcassidy2000/math/blob/423b9524f2d444071d9108d13db7437be1267314/research/littlewood-frobenius-tournament-twice-odd-prime-skew-ranks.md). Take an odd prime p and n=2p². On the cyclic sheet packet, pairwise comparisons are translation invariant, with entries ±1 except the diagonal and compulsory antipodal ties. Ranks are over characteristic zero. For p≥5 the exact spectrum is

    p²−1 + {0, p−1, p²−p, p²−1}.

For p=3 it is {8,14,16}: rank 10 cannot occur. Among the 256 labeled cyclic comparisons on 18 sheets, the counts are respectively 40, 120, 96.

## Proof

Use C_2 × C_m with m=p². On the two C_2 characters the circulant splits into two skew rows A and B on C_m. Exactly one of A(d),B(d) is ±1 for each nonzero d, and the other is zero; choosing the row and sign independently on each ±d pair realizes all comparisons. Indeed these are the half-sum and half-difference of the two original ±1 comparisons; the common factor two does not affect the ranks. The sum A+B is a complete cyclic tournament row on m vertices. Its polynomial has no nontrivial m-th root zero: at a hypothetical root ζ≠1, reduce modulo a prime above 2. The nontrivial odd-order root retains its order (the roots of x^m−1 stay distinct modulo 2), and sum of the nonconstant residues ζ+...+ζ^(m−1) is 1 in that reduction, a contradiction.

Thus each of the two nontrivial orders p and p² contributes its totient at least once; it contributes twice exactly when neither character row vanishes at that order. There are no partial contributions: the rows are rational, so a primitive zero removes the entire cyclotomic orbit. The contributions at order 1 are both zero by skew symmetry.

For a row on p² points, vanishing at order p² is exactly being constant on each residue class mod p. This follows by division by Φ_(p²)=1+x^p+...+x^((p−1)p): the remaining factor has degree <p. Vanishing at order p is equivalent to the sums on those residue classes all being equal, by Φ_p; skew symmetry makes the common value zero.

* No extra order: assign the whole tournament to A and leave B zero.
* Extra order p² only: put the multiples of p, with arbitrary skew signs, in A, and put the rest into B. Pick B nonconstant on residue 1 mod p. Then A vanishes at order p and both rows are nonperiodic mod p.
* Extra order p only: for p≥5 set A=+1 on residue 1 and −1 on residue −1, zero elsewhere. On the complementary row B set residue 2 to +1 and −2 to −1, and fill all remaining pairs, including the nonzero multiples of p. Then both have nonzero residue sums but A vanishes at order p². For p=3 any nonzero row vanishing at order p² must fill the only nonzero residue pair ±1 with constant opposite signs, leaving the other row supported on multiples of 3. Its residue sums vanish. A zero row cannot furnish an extra order either. This rules out rank 10.
* Both orders extra: let A be supported just on ±1. In B give all still-available sites with residue 1 the same positive sign, and fill the other skew pairs. Both rows have nonzero residue sums, while the partially filled residue class in each row makes it nonperiodic mod p.

The counts for p=3 follow by enumerating the four options for each of the four nonzero difference pairs on C_9: sum residues mod 3 for the order-three test and check periodicity mod 3 for the order-nine test. These are character ranks of the marked graph; they neither count nor construct an integral Frobenius lift.
