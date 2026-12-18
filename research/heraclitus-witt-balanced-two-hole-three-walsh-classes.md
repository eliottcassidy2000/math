# Balanced two-hole faces have at most three nonsingleton Walsh classes

Consider a parity face of the d-cube with d a power of two, d≥16. Take N−2 same-parity centers at pairwise distance at least four, N=2^(d−1)/d; let W be their 2d uncovered opposite-parity vertices. Assume every coordinate column on W is balanced. The [two-hole biased-completion and Walsh-class reduction](https://github.com/eliottcassidy2000/math/blob/a240d8274f58ec3ea6c78860565743b9ae29b8aa/research/split-witt-two-hole-biased-completion-and-walsh-classes.md) partitions these columns into classes by nonzero pair sign correlation. It shows two columns in a class can be oriented to differ on precisely four rows, and that those four rows are an affine plane on which every coordinate is nonconstant.

Then either **all pair correlations vanish**, or there are **at most three classes and every class has even size**. In particular a noncompletable two-hole face that has some correlated columns has either two or three even classes, since the known one-class case completes. The completely orthogonal pattern is not excluded here.

## Fourth moments identify the linear type on a discrepancy plane

Take a correlated pair i,j and orient their signs to disagree just on the four-row affine plane E. Viewing each coordinate restricted to E as a binary affine function, it is nonconstant. There are exactly three nonzero linear parts on an affine 2-plane. For any k,l outside {i,j}, let M_2 be the pair sign sum of chi_k chi_l over W and M_4 the sign sum of chi_i chi_j chi_k chi_l over W, using the oriented signs. Then

    M_4 − M_2 = −2 Σ_(x∈E) chi_k(x) chi_l(x).

The right side is zero if k,l have different linear parts on E, and is +8 or −8 if their linear parts agree. Indeed a nonconstant affine character on a two-plane is balanced, while a constant one has sign sum ±4.

The signed Walsh moment on any coordinate set of size t is a multiple of 2(d−2t). This is the same exact neighbor multiplier as in the earlier proof: the opposite face has zero total sign for these proper nonempty coordinate sets, the centers contribute sums of an even number of signs, and orientations change at most the overall sign. The total sum on W has absolute value at most 2d. Consequently M_2 lies in {0,±2(d−4)}, and M_4 in {0,±2(d−8)} when d≥32. At d=16 include the additional ±32 possibilities for M_4. In every case d≥16 the only common value is zero and every nonzero allowed moment has magnitude >8. Therefore

    k,l correlate globally  iff  their restrictions to E have the same linear part.

This equivalence names exactly the information that is visible on the four-row plane. It is stronger than just saying each coordinate is balanced there. The special d=16 endpoint survives the fourth-moment extra multiples because they still do not overlap the pair-moment values.

## Count the classes and their sizes

The d−2 coordinates outside i,j are partitioned by at most three linear parts, hence represent at most three original classes. If any correlated pair exists but every original class had size at most two, those d−2 columns would require at least (d−2)/2 classes, greater than three. Thus there is a class of size at least three. Choose i,j in that class; all original classes are now still represented outside the pair, so at most three exist, and each has a distinct linear type on E among the outside coordinates.

All rows in W lie on a common parity face, even after coordinate orientation. Therefore the sum of the d affine coordinate functions on E is constant, so the XOR of their linear parts is zero. On E the oriented columns i,j differ by a constant and hence share a type; removing them changes no linear XOR and changes no type count modulo two. For the three nonzero types in a binary two-dimensional dual, a zero XOR means their multiplicity parities agree. There are d−2 even many remaining coordinates, so it is impossible for all three multiplicities to be odd. Thus every outside class count is even, and restoring i,j preserves evenness of the original class counts.

This leaves a specific obstruction: either a completely orthogonal balanced hole matrix, or two or three even coordinate blocks with the exact discrepancy-plane test. It does not assert that any of these obstructions can occur as the hole set of a code, or that the five-mark frontier is settled. The transferable idea from the [two-hole affine Hamming cycle archive](https://github.com/eliottcassidy2000/math/commit/c492309d9698f911770a66ee0f4fbf8c1aad1775) is to retain named discrepancies until their moment differences can be compared, rather than counting total coverage alone.
