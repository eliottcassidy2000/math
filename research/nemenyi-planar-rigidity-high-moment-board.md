# Every distinct high-moment board of degree at least five is planar

A general geometric obstruction independent of coefficient alphabet, extending the finite alphabet moment bound. In a d by d array, d≥5, suppose the d² coefficient vectors in a real affine space are distinct and every row and column has equal power sums of all scalar linear projections through degree d−2. Then the entire array lies in one affine plane (possibly a line).

## Small-support separation lemma

Let S consist of 2q distinct points, q≥3, in a real affine space. Suppose nonzero signed weights at all of them annihilate every polynomial of degree≤q−1. Then the affine span of S has dimension at most two.

Assume otherwise. If some line contains at least q+1 points, choose x∈S outside the line. An affine hyperplane can contain that line and avoid x. At most q−2 other points remain outside it besides x. Cover each with a hyperplane avoiding x. The product of these ≤q−1 defining linear polynomials is nonzero at x and zero at every other point of S, contradicting moment annihilation.

Otherwise each line contains ≤q points. Choose x∈S. Partition S\{x} by the unoriented lines through x. Each class has at most q−1 points, and at most two classes have q−1. Select three points such that their difference vectors from x are linearly independent and they hit every size-(q−1) class. If no class is saturated, choose any independent triple, possible since the affine span has dimension≥3. If one is saturated, extend a nonzero vector from it to an independent triple. If two are saturated, there is exactly one point remaining outside those two classes; its direction must complete the two independent directions since the span has dimension≥3. In all cases a hyperplane contains the triple and avoids x.

The remaining 2q−4 points lie in classes of size≤q−2, hence can be paired across distinct classes. For example list each class consecutively and pair position i with position i+q−2 in the list of 2q−4 points. Each interval of one class has length≤q−2, so those positions lie in different classes. Each pair lies on a line not containing x, and has a hyperplane through it avoiding x. Multiplying the linear factors for the one triple and q−2 pairs again produces a degree-(q−1) separator and contradiction.

This proof is a direct Cayley–Bacharach style covering, not a cited classification theorem.

## Application

Put q=d−1. Equality of scalar powers through d−2 implies equality of all multivariate moments through q−1 by coefficient comparison. Any row-column pair shares exactly one point, so its difference of counting measures after cancellation has support exactly 2q with nonzero weights ±1. The lemma implies the remaining row and column lie in a common plane. Therefore in a fixed row, every deletion of one point leaves a set spanning dimension≤2. If the complete row had affine dimension≥3, four affinely independent points would remain after deleting any fifth point, contradiction because d≥5. The complete row is planar.

Choose that row's affine span H. For each column, moment equality at degrees one and two gives the same mean and covariance matrix as the row. The range of a positive covariance matrix is exactly the span of the centered support, since u^T Cov u vanishes iff u is orthogonal to every centered point. Thus every column lies in H. So the whole board is planar.

Contrast d=4: deletion leaves three points, always planar, and the generic orthogonal quartic board lives naturally in a larger parameter setting. The theorem does not exclude fixed scalar charts or planar charts. For a truly independent general affine family, view each label as its coefficient vector, including its constant coefficient by homogenization.

Archive connections: [quartic Hodge Cayley–Bacharach support](https://github.com/eliottcassidy2000/math/commit/e6b757bdbcd29d2fba8c7d16c7d42ebdd1d9a56f), [March RMT hyperplane inequality](https://github.com/eliottcassidy2000/math/commit/48e850df2e4ddb0a397332bde30510b2e6e646fa), [Sylvester–Euclid five-chain Bott slots](https://github.com/eliottcassidy2000/math/commit/dfbaf36f0b1e1432eb29c05ff59d51fc8154bd14). In the higher-degree extension of cubic prime-grid carriers, the obstruction is now geometric: arbitrarily many independent linear coordinates cannot increase intrinsic dimension above two. No actual prime-gap statement follows.
