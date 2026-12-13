# The Selfridge single-flip check costs six bits if it must commute with the clock

Use the 36-bit valid-cover words. In the [exact one-error census](https://github.com/eliottcassidy2000/abstract-structures/commit/dd898d4de08c49dfce3daa2e141888ad7caefd3c),
the words have no distance-one pairs. Their distance-two supports
are precisely pairs in a common triple {i,i+12,i+24}. With fixed
labels, two linear check bits suffice: give the three positions
different two-bit columns. Now require the check to commute with
rotating the 36 raw coordinates: for a linear map H to F2^b there
is an invertible A on its image satisfying H(Sx)=A H(x) for the
one-site shift S on all raw inputs. We need not prescribe the
coordinates of A in advance.

**Theorem.** The least b for a linear equivariant one-error
check is six. Six also suffice equivariantly under every affine
relabeling i↦ui+c of Z/36.

**Lower bound.** Restrict the target to the image of H; A^36=I.
The column at position i is A^i v for v=H(e_0). A distance-two
pair at {0,12} must get different checks, so A^12 v≠v.
In characteristic two the minimal polynomial of A divides
X^36−1=(X^9−1)^4. If no root is a primitive ninth root, the
minimal polynomial divides (X^3−1)^4=X^12−1, contradicting that
column distinction. The order of 2 modulo 9 is six, so an
irreducible factor for a primitive ninth root has degree six.
The target dimension is therefore at least six. This argument
is about equivariance on raw registers; it makes no such
lower-bound claim about arbitrary nonlinear re-encodings.

**Attainment.** In F64 let a have order nine and set H(x)=sum_i
x_i a^i. Then a^i, a^(i+12), a^(i+24) are pairwise different.
Appending H raises the minimum Hamming distance to at least
three, including possible flips of check bits themselves. Under
shift H is multiplied by a. A multiplier u of Z/36 reduces
mod 9 to 2^j for some j, so the induced check map is Frobenius
to the jth power. Translation and multiplication therefore
give the claimed full affine covariance. In this frame the same
displacement 12 that collapses at order 3 survives at order 9.

The separate arithmetic trie and the lower-bound proof for
unshifted/shifted Rule 90 are not assumptions about the
sufficiency of this check. This is a marked repair law on
the existing valid-cover states.
