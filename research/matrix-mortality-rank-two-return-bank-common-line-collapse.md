# A common line collapses the rank-two return bank in dimension three

The [rank-two separator reduction](https://github.com/eliottcassidy2000/math/blob/5e537649e84d9e72d9a0080d87436ae7b5d7283f/research/matrix-mortality-low-cell-marked-return-and-integral-lattice.md) produces the infinite family C_n=VA^nU, where A is an invertible rational 3×3 matrix, U:Q²→Q³ is injective and V:Q³→Q² is surjective. The [expanding-chart argument](https://github.com/eliottcassidy2000/math/blob/3ba8c6def0c51e6bc7e0149d0dbd226ac6404fcb/research/matrix-mortality-rank-two-separator-infinite-expanding-bank.md) suffices in one promised subclass. In fact the common rational chart in that subclass implies a stronger dimension-three collapse, without expansion, height bounds, or finitely many singular C_n.

**Theorem.** If the C_n have a simultaneous invariant rational line and at least one C_n is nonsingular, then the original pair A,UV is immortal. Even without a nonsingular C_n, the common-line subclass is decidable.

Choose coordinates in Q² making the common line the first coordinate axis, and write u_1,u_2 for the columns of U and v_1,v_2 for the rows of V in those coordinates. All C_n are upper triangular, so v_2 A^n u_1=0 for every n. Let
```
K = span_Q{A^n u_1 : n≥0}.
```
This is A-invariant, nonzero, and contained in ker(v_2). Hence its dimension is one or two. If it is one, u_1 is an eigenvector of A with nonzero eigenvalue λ; the first diagonal of every C_n is (v_1 u_1)λ^n. If it is two, the one-dimensional quotient Q³/K carries A by a nonzero eigenvalue μ; the second diagonal of every C_n is (v_2 u_2)μ^n. In either case **one diagonal sequence is either identically zero or nowhere zero**. This conclusion uses the compression from three ambient dimensions to two, not just triangularity of an arbitrary 2D generator bank.

With a nonsingular C_n the singled-out diagonal is nowhere zero. Its product in any word stays nonzero, proving immortality. If it vanishes identically, a zero product requires the other diagonal to vanish at some C_n as well; conversely that C_n is strictly upper triangular and its square is zero. The other diagonal is a scalar recurrence of order at most three and its zero set has decidable emptiness. If the singled-out diagonal is nowhere zero despite every C_n being singular, the same immortality argument applies.

The common-line premise is decidable by testing C_0,C_1,C_2 for a line in common, since every later C_n is their rational linear combination by Cayley–Hamilton. Rational invariant lines of a nonscalar 2×2 matrix are its rational eigenlines; if all three matrices are scalar every rational line works. One can also compute K directly from u_1,Au_1,A²u_1. If only the nonsingular C_n preserve the line and the singular exceptions are finite, the premise still holds: the lower-left recurrence vanishes on the entire tail and must vanish backwards because A is invertible. In particular the formerly promised uniformly expanding case with finitely many singular C_n is already immortal for this structural reason.

Thus any genuinely difficult rank-two-separator instance must, in particular, avoid this rational common-line obstruction. The result does not settle the unrestricted two-generator 3×3 cell, and it does not apply to the two unrelated invertible Möbius maps in the three-generator 2×2 cell.
