# One crossed face reads the dyadic center; its linear budget jumps from one to three

In the [16-vertex Gram-blind trade](https://github.com/eliottcassidy2000/math/blob/2a34e902075856c0cdbd9a787f7047d39d99e72e/research/latin-tournament-16-vertex-gram-blind-dihedral-quaternion-trade.md), take the (b,b,e) **dihedral** face but evaluate its relation on a **quaternion** assignment. After normalizing the two axes its ordered residual is x_b x_b x_e^(-1)=Z, the central involution. On a dihedral assignment the same marked face is flat. This is a crossed read of a possible cyclic face in the shared tournament, not holonomy of an imposed flat face. It needs neither generator matrix separately. Its last digit can be read directly as the comparison of the named output z to e.

Use the [dyadic last-digit theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/01f28fc2315af48f86bc8c81454a44df28e2ca85/research/quaternion-rank-two-dyadic-precision-last-digit.md): a faithful quaternion frame mod 2^n has Z=I+2^(n−1)M with M nonzero over F₂. Here a linear read is a binary linear functional of M, with the frame marked. A full matrix equality test is not charged as one linear bit. Since Z is the commutator, det Z=1 and tr M=0. The three independent coordinates are M11, M12, M21.

## Mod 8: one pooled bit, two raw entries

Write the generators as A,B with A²=B²=Z and BA=Z AB. If A and B are both identity mod 2, put A=I+2X and B=I+2Y. Mod 2, M=X+X²=Y+Y². For a binary 2×2 matrix X, X+X² is either scalar or nilpotent, by Cayley–Hamilton. The only invertible possibility is M=I. This would force both X and Y to have trace and determinant one; the two such matrices in GL₂(F₂) commute. But BA=Z AB requires YX−XY=M, a contradiction.

If the mod-2 image is nontrivial, swap generators or replace B by AB to arrange A mod 2=I+N with N nonzero nilpotent and B=I+2Y. These replacements keep both squares Z and the quaternion relation. Inversion conjugacy and A²≡I mod 4 give [Y,N]=0 mod 2. Every binary matrix commuting with N has trace zero. Therefore Y+Y² is nilpotent and M cannot be invertible. All three nonzero nilpotent binary matrices occur: use the explicit mod-8 family in the last-digit theorem and conjugate the Jordan nilpotent by GL₂(F₂), lifting the basis changes. They are E12, E21 and the all-ones matrix. The linear bit M11+M12+M21 is one on all three; it is zero on the dihedral face. One raw entry cannot do this, but the two off-diagonals suffice.

## Mod 16: three linear bits, even with feedback

All seven trace-zero nonzero digits occur. It suffices to provide three representatives, since under conjugation the nonzero trace-zero matrices are grouped as nilpotent, scalar I, and I plus a nonzero nilpotent:
```
M         A (row-major)   B (row-major)
E12       7,1,0,1         1,4,0,1
I         0,9,1,0         0,3,3,0
I+E12     7,1,8,1         5,7,0,3
```
Each pair verifies A²=B²=I+8M and BA=(I+8M)AB by direct multiplication. A nonidentity center gives a faithful Q8 action. Thus three coordinate bits suffice, and the all-zero adaptive transcript with fewer than three queries would leave a nonzero digit in its common kernel. This lower bound does not presume a fixed bank. The result models the precision jump for a particular cyclic face: it does not turn the dyadic finite frames into a compatible tower.
