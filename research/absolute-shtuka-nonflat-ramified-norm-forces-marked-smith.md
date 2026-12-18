# Nonflat norm types are forced in one-direction marked orders

Generalizes [Heraclitus's odd-length quadratic case and flat interlacing](https://github.com/eliottcassidy2000/math/blob/f1dd72b80ef4ca3dc75ee4de015f88117f4d6af7/research/heraclitus-shtuka-one-direction-conductor-smith-interlacing.md) to every ramification degree, including mixed unramified and ramified extensions. This is about a marked local order, not cross-prime shtuka descent.

Let R be a complete DVR with uniformizer pi, O the maximal order of a finite local extension with ramification degree e, residue degree f, and n=ef. Put B=R+pi^c O. For nonzero alpha in B write its extension valuation as er+s, with 0<=s<e. If s>0, necessarily r>=c, and the Smith exponents of multiplication by alpha on B are exactly

    (r−c, r repeated (e−s)f−1 times,
     r+1 repeated sf−1 times, r+c+1).

In particular the norm valuation alone determines the Smith type whenever the normalized order's list is nonflat, since the norm valuation is f(er+s). In the flat case s=0 the previous scalar-depth ambiguity still applies. The nonflat list is forced, not just squeezed between conductor bounds.

## Proof

Write beta=pi^(−r) alpha. It lies in the maximal ideal of O but is primitive over R (not in pi O). Multiplication by beta on O has (e−s)f zero exponents and sf one exponents: beta O contains pi O, and O/beta O has residue length sf. Choose an R-basis beginning with 1 such that the scalar-coordinate functional mod pi factors through the residue field of O. This is possible by choosing a basis in the residue field beginning with 1 and then lifting a basis of the kernel of O/pi O -> k_O. In that basis the whole first row of multiplication A for beta lies in pi R. Its first column has a nonscalar unit entry, since beta is primitive. This also proves r>=c for alpha in B: that nonscalar coefficient of alpha has valuation r.

After replacing the nonscalar basis by pi^c times itself, pull out pi^(r−c) from the multiplication matrix. The resulting integral matrix has first column (pi^c A_11,A_21,...,A_n1), and each other column has an overall factor pi^c, with an additional pi^c on its first entry. Pivot on the nonscalar unit entry of the first column. The complementary matrix is pi^c times the corresponding Schur matrix H_0 of A, with one extra pi^c on its scalar row. This identity follows directly from the pivot formula: a nonscalar row is changed by A_i1 times the pivot row, while the scalar row is changed by pi^c A_11 times that same row.

The Smith list of H_0 is that of A with a zero deleted. Its scalar row is still entirely divisible by pi. Divide just that row by pi to get H_1. Since the image of H_0 contains pi R^(n−1), the image of H_1 contains both the scalar basis vector and pi times the full codomain. Thus its scalar direction splits off integrally, and its other exponents are zero or one, with exactly sf−1 ones by the determinant. Putting back the scalar row multiplies this split direction by pi^(c+1), before the common pi^c complementary scale is restored. Add the first unit pivot, then the outer multiplier pi^(r−c), to obtain the displayed list.

For O=Z_2[varpi] with varpi³=2 and B=Z_2+4O, the elements 4varpi and 4varpi² give (0,2,5) and (0,3,5). In the basis (1,4varpi,4varpi²) both matrices are weighted permutations, so their entries independently check the lists. This is an exact local normalization comparison; it does not assert recovery of the full marked gluing decisions from the norm.
