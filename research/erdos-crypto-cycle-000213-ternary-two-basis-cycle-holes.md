# Exact odd/even cycle obstruction for two ternary bases

Cycle 57/223. [Source 213](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof) proves a universal additive-basis bound. This note studies a smaller two-basis family over F3, with an exact cycle-counting mechanism rather than a new universal bound.

## Theorem
Take the standard basis and the columns of the signed cyclic matrix A=I+D P on F3^l, l≥2, where P shifts coordinates cyclically, D has diagonal a_i∈{1,−1}, and A is invertible. The subset sums of these two bases cover ALL 3^l vectors if l is odd, and all but exactly one if l is even. The missing target on an even cycle is t_i=0 where a_i=1, t_i=2 where a_i=−1. For a block-diagonal union of such invertible cycles, the covered count is the product of 3^l for odd cycles and 3^l−1 for even cycles; isolated diagonal nonzero blocks contribute 3.

## Proof
A target t requires x+Ay=t with x,y∈{0,1}^l. At coordinate i the legal y_i,y_(i+1) pairs are those with y_i+a_i y_(i+1)≠t_i+1 (mod 3), since x_i must be 0 or 1. Each legal-pair Boolean transfer matrix is either a permutation matrix (two allowed positions) or a matrix with three ones. If a_i=1, the permutation case excludes the sum 1, so occurs at t_i=0 and is identity. If a_i=−1, the permutation case excludes equality (sum 0), so occurs at t_i=2 and is the swap. Each other target coordinate gives a three-one matrix.

The number of binary cyclic y solutions is the trace of the product of these 2×2 matrices over the ordinary integers, because each local adjacency is required exactly once and x is uniquely determined by y. In Boolean multiplication, all matrices have nonempty rows and columns. If at least one factor has three ones, the product has at least three ones: rotate the cyclic product to start with that factor, one row is full and the other nonempty, properties preserved by multiplying on the right by a matrix with no zero rows/columns. Its trace is positive (and trace is cyclic, including in the integer count). Hence the only potentially missing target is the all-permutation choice. Its permutation product is swap exactly when the number of negative a_i is odd.

Now determinant A=1−(−1)^l ∏a_i, as only identity and the full cyclic matching contribute to the determinant. Over F3 invertibility is equivalent to l+#negative odd. Thus #negative is odd precisely for even l, giving the exact classification and unique missing target. Block independence proves the product count. This is a concrete elementary cycle obstruction, not merely a group-order parity echo.

## Independent finite controls
All 126 signed invertible banks of lengths 2 through 7 and all their targets tested by ordinary integer transfer matrices (167,958 target-bank pairs): holes per bank alternate one,zero by length as proved. In rank two all 48 matrices GL2(F3) were also directly checked: the 40 with a unique support matching cover nine, the remaining eight cover eight. In rank three, a nonunique matching need not prevent coverage; an odd cycle is already a concrete counterexample. This warns against extrapolating the two-dimensional obstruction to arbitrary change matrices.

## Three archival roots
- [September pentagon operator and Collatz trichotomy](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): odd-cycle closure versus the Petersen transition now has an exact finite two-state transport counterpart.
- [Matching and cycle-rich H structural probe](https://github.com/eliottcassidy2000/math/commit/76826d1ec7439572adb69532ccd974983b2b363e): the determinant only sees the two global matchings, while transfer retains the distinct local cycle choices.
- [Paley23 Golay M24 cycle-shape census](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907): named cycle shapes produce different coverage deficits even with identical total basis sizes.
Peer Euclid's reciprocal odd-cycle factors and Cauchy's projective product-vanishing rungs retain genuine cycle geometry. Here a single all-permutation two-state loop is the complete obstruction in a sparse chart. This neither improves the source's general basis bound nor proves an odd-cycle statement about Collatz.
