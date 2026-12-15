# The Fermat spine has its own ternary twist density

The [mod-40 local classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) gives 3/8 for the -3 orientation twist over uniform projective 3-adic parameters. The actual Fermat spine has density **1/16** instead. This is one precise instance of the [marked-port distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/d22b94b82034af8b1537aaf23b4a21c13230f7fa/abstract-concepts/berggren-tetrahedral-ports-to-fermat-dyadic-separation.md) and the [older 17-adic Hensel torsor](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/07-reflections/fibonacci-berggren-17adic-hensel-torsor-and-tournament-loss-20260815.md): the chosen orbit determines which cylinders occur, not merely the ambient residue ring.

Let F(t)=3t⁴−16t³+30t²−32t+27 and t_s=2^(2^s) for s≥1, so the rung hypotenuse is F_(s+1) in Fermat-number notation. For positive squarefree D, consider whether D F(t_s) is a square in Q₃ (this is the twist d=−D). The following proportions hold on **any interval of L successive indices** with error O(log(2+L)/L), with an absolute constant:

| Twist parameter | Square proportion |
|---|---:|
| 3 does not divide D | 3/16 |
| 3 divides D and D/3 is 1 mod 3 | 1/16 |
| 3 divides D and D/3 is 2 mod 3 | 9/16 |

**Orbit.** For k≥2, 2 is primitive modulo 3^k: v₃(4^m−1)=1+v₃(m). The exponent 2^s modulo 2·3^(k−1) runs once through the even residues prime to 3 every 2·3^(k−2) indices. Hence t_s runs once through precisely the residues t≡4 or 7 mod 9, at all depths k, with each admissible residue occurring in one index class modulo 2·3^(k−2).

**Splitting.** For t≡4 mod 9, F(t)/3 is 2 mod 3, so v₃(F)=1 throughout this entire half of the spine. It contributes zero if 3∤D or D/3≡1, and contributes 1/2 if D/3≡2. For t≡7 mod 9, F≡0 mod9 and F′≡1 mod3. There is a unique 3-adic zero in that ball, and F maps the ball onto 9Z₃ with derivative a unit, bijectively preserving its normalized Haar measure. Conditional on being in that ball, one prescribed leading unit at valuation j≥2 has probability 3^{-(j−1)}. For 3∤D sum the even j≥2, giving 3/8 conditional and 3/16 overall. For 3|D sum the odd j≥3, giving 1/8 conditional and 1/16 overall. Changing the unit sign only interchanges equal-size shells in this ball.

**Error.** Each permitted valuation-and-unit shell beneath precision k corresponds to exactly one admissible residue mod 3^(j+1), hence one index class. Counting the first k shells costs O(k) discrepancy on any interval, and the remaining unresolved root ball mod 3^k contains O(1+L/3^k) indices. Taking k comparable to log₃(2+L) proves the estimate. The positive quartic has no rational zero on this spine; the bound would still hold even if the zero itself were visited.

**Exact finite check.** Iterate t←t² modulo 3^10 from t=4 for one full period of 13,122 steps. The definitely split and unresolved counts for D=3 are 819 and 3; for D=123, 7,380 and 3; for D=1 or 2, 2,460 and 1 each. This is a statement about local fibers on a deterministic orbit. It does not give rational points on generic orientation twists, global rational density, or a primality criterion.
