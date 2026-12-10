# Nine errors give the first affine spectral collision, and one deletion separates it

The [sparse channel moment theorem](slack_seminar_hamming_puncture_high_root_affine_dependency_census_20261210.md) identifies the new Hamming-puncture spectrum by the even affine-dependency weight enumerator. The first size at which that enumerator fails to determine the affine error configuration is exactly **nine**. A single marked-deletion experiment separates the exhibited pair.

## Two exact configurations

Encode the five binary coordinates by the bits of an integer. Take the two ordered lists in \(\mathbb F_2^5\):
\[
A=(9,17,1,30,2,4,8,16,0),\qquad
A'=(21,1,6,2,4,24,8,16,0).
\]
Their respective binary dependency generators, encoded with the least significant bit marking the first listed site, are \((325,390,504)\) and \((147,284,480)\). Equivalently, their generator columns (low to high row dot-product settings) are
\[
(1,2,3,4,4,4,5,6,7),\qquad (1,1,2,2,3,4,4,5,6).
\]
Indeed the three given masks have even weight and zero XOR of sites. Both lists contain \(0,1,2,4,8,16\), so the affine rank is five and the three independent masks generate the full dependency code. Their nonzero weight ledgers are the same:
\[
1+3z^4+4z^6.
\]
For \(A\), weight-four words correspond to row combinations \(1,2,3\), and sum to zero. For \(A'\), they are \(1,2,4\), linearly independent. This is an invariant under coordinate permutation, so no affine equivalence exists. The two configurations have identical squared Walsh data as distributions, and exactly the same channel spectrum, in every affine embedding large enough for the sparse high-band interpretation.

## Why eight cannot collide

For \(t\) distinct sites of affine dimension \(r\) the dependency code has dimension \(k=t-r-1\), is even, and has minimum nonzero weight at least four. The code determines the affine configuration up to equivalence: append a constant row to a coordinate matrix, regard the augmented columns as the images of the standard basis, and take its kernel. A coordinate permutation of that kernel induces an invertible map on the augmented span preserving the functional whose value is one on every site. This descends to an affine identification.

For \(t\le8\), \(t\le2^r\) implies that the only possible \(k\ge4\) case is \(t=8,r=3\); the site set is then the entire affine 3-flat. If \(k\le2\), the weight enumerator specifies the weights of all generator combinations up to a linear reordering, because \(\mathrm{GL}_2(2)\) acts as the full permutation group on its three nonzero elements. Such an assignment determines all generator-column multiplicities by Walsh inversion (including the zero columns, using the known length). If \(k=3\), the seven nonzero weights are even and at least four. Their sum is a multiple of four, since each nonzero generator column contributes exactly four. The length at most eight restricts the sum to 28 or 32. Thus all seven weights are four, or there are two sixes, or there is one eight, with all other weights four. The action of \(\mathrm{GL}_3(2)\) is transitive on singletons and on unordered pairs of nonzero vectors, so these patterns also have a unique assignment up to linear reordering. Hence the enumerator determines the affine set through eight.

## One mark restores separation

Deleting one marked site restricts dependencies to codewords whose coordinate there is zero. In \(A\), three possible marks lie on zero weight-four dependencies and six lie on two; the surviving weight-four counts over the nine deletions are \(3,3,3,1,1,1,1,1,1\). In \(A'\), six marks lie on one and three on two; the surviving counts are \(2,2,2,2,2,2,1,1,1\). The unmarked collision disappears after this one extra row of readings. No full labelled dependency matrix is required to tell this pair apart.
