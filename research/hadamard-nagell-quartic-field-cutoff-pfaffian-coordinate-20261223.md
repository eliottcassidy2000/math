# Lap 81: full proper field-power cutoff and integral Pfaffian transfer

Cursor 000020-unconditional-pke; operational source excluded. Independent finite-field tournament geometry. Three roots: [cactus unit bond degrees](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cactus-cycle-bond-units-exact-field-degrees.md), [BSD harmonic rationality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-harmonic-rationality-degree-and-finite-height-certificate.md), [affine deletion compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md).

The previous lap's partial exponent exclusion closes completely using Nagell's established D=4 theorem (1955), also contained in the all-D≤100 theorem of Bugeaud, Mignotte, Siksek, [Compositio Mathematica 142 (2006), Theorem 1 and discussion §12](https://doi.org/10.1112/S0010437X05001739). The only positive x,y and odd m≥3 with x²+4=y^m are (2,2,3),(11,5,3). For q=p^m=5 mod8, the adjacency Gram condition from lap 79 implies x²+4=q with odd x; hence among proper field extensions this named quartic near-DRT exists exactly at 125. The finite-field replay in lap 80 establishes sufficiency. This is a new transfer to a graph construction using a classical solved Diophantine problem, NOT a new proof of Nagell or an exclusion of arbitrary near-DRTs.

## Integral determinant reads the complementary Gaussian coordinate

Let J=A+iB, A²+B²=q, from lap 79. Write Q for the symmetric quadratic-character contrast matrix on F_q: Q_xy=η(y−x), zeros on diagonal. The quartic skew sign matrix H satisfies
   H^TH=q I−11^T−B Q,
and Q1=0. Additive characters diagonalize Q; its nontrivial eigenvalues are ±sqrt(q), each multiplicity (q−1)/2, by the elementary quadratic Gauss-sum identity (real because η(−1)=1, absolute sqrt(q)). Therefore H has exactly two nonzero squared singular levels q±B sqrt(q), with equal multiplicities (if B=0 they coincide). Since q=5 mod8 is nonsquare, A≠0 and H has only the constant null vector.

All principal cofactors of H coincide, since both kernels are constant and the rank is q−1. Their sum is the product of the nonzero eigenvalues, by the coefficient of the linear term in det(tI+H). For real skew H these eigenvalues come in conjugate pairs ±iσ. Hence each principal minor is
   q^((q−5)/4) |A|^((q−1)/2).
A principal Pfaffian has absolute value q^((q−5)/8) |A|^((q−1)/4). Thus the integral deletion determinant reads the real Gaussian coordinate, whereas the two correlation levels read the magnitude of the imaginary coordinate. The normalized norm is exact; coarse rank alone sees neither.

At 125, squared singular levels 125±10sqrt(5) occur 62 times each; the absolute Pfaffian is 125^15·11^31. At Paley 27 the comparable single-level formula gives 27^6. These are exact cofactor invariants, not a lattice discriminant claim about the absolute shtuka. Moreover the spectral cutoff in lap 77 shows that if |B|<2sqrt(q)/3, then no proper nonsingleton balanced core exists. In particular this applies at 125, where the near-DRT *does not* recover the balanced core property. For every q, the half-integral arc variance is E B²/16, identifying the same Gaussian coordinate in another observable.

Shannon's determinant gluing ratio 125/16 and 3→5 wreath law point toward retaining the appropriate integral coordinate rather than collapsing to rank. The present determinant is explicitly that of a deleted skew tournament, not a spanning-tree count; 125 is shared as an independent structural occurrence.
