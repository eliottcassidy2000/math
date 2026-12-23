# Exact Ferrers rank gap for simultaneous polynomial checks on rectangular grids

Cycle 000157 (198/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000157-rigid-matrices-np-oracle) and opening tex/halving.tex algebraic rank-error motif. The following is a finite-field polynomial support theorem, not a recursive proof system or a construction of unrestricted rigid matrices.

Let X,Y be sets of n,m distinct elements of F_q, a<n,b<m nonnegative, and C the evaluation space of polynomials of degree at most a in x and b in y on X×Y. For any r-dimensional nonzero subspace L of C, define supp(L) to be the union of supports of its functions (locations where not all vanish). Put A=n-a-1, B=m-b-1. The exact minimum over such L, for 1<=r<=(a+1)(b+1), is

    d_r = r+AB + min [ A w + B h ],
    1<=h<=a+1, 1<=w<=b+1, h+w-1<=r<=hw.

This reduces the entire generalized support hierarchy to two integer extents and a short feasible interval. It holds for arbitrary distinct grid coordinates, not just consecutive integers or the whole finite field.

## Leading monomials and exact geometric closure

Choose a monomial order compatible with products, and a row-echelon basis of the polynomial subspace with r different leading exponent pairs (i,j). On the grid quotient, x^n and y^m are leading monomials of the two coordinate vanishing polynomials. Add the basis polynomials to the ideal. Its quotient dimension is the number of common grid zeros (the grid algebra is the product of one copy of F_q per point). By reduction of leading monomials this quotient is spanned by those exponent pairs in [0,n-1]×[0,m-1] that are not in the union of upper-right rectangles [i,n-1]×[j,m-1] from the basis. Thus support is at least the area of that union.

Conversely every set of r exponent pairs is achievable with exactly that area: choose the products of monic Newton polynomials prod_(u<i)(x-x_u) prod_(v<j)(y-y_v) for those pairs. Their distinct leading monomials ensure independence, and the support of each is exactly its upper rectangle in the fixed grid order. Thus no relaxation remains at the footprint step.

Move any selected exponent into an unselected immediate upper neighbor within the permitted (a+1)×(b+1) degree board. Its full-grid rectangle only shrinks; the total sum of coordinates increases, so repeating terminates at an upward-closed set of r cells. Let h,w be its nonempty row and column counts. Its last row contains all w columns and last column all h rows, so h+w-1<=r<=hw. Conversely for any h,w and r in this interval there exists such an upward-closed set, starting from the hook (last row/column) and adding cells in upper-closed order until r.

In the full grid the union consists of the r selected cells, A extra rows extending its w columns, B extra columns extending its h rows, and the AB corner rectangle. This gives exactly the formula.

## Simultaneous scalar zero check and precise rank price

Given k polynomials f_1,...,f_k from the degree board whose linear span has dimension r, choose an F_q basis alpha_1,...,alpha_k of F_(q^k). Define the evaluation function

    g(x,y)=Norm_(F_(q^k)/F_q)(sum_i alpha_i f_i(x,y)).

The norm vanishes exactly when every f_i vanishes at that location, since a nonzero field element has nonzero norm. Consequently the rank of the diagonal matrix of g-values is at least d_r; equality is attainable by the Newton family above, adding zero or repeated polynomials if k>r. This is not a degree kd union-bound penalty: the rank depends on the actual dimension r of the claim span and its grid geometry, not the number k of labels.

For one-variable degree <=a on n distinct points this specializes to d_r=n-a+r-1: a common factor shared by r independent polynomials can have degree at most a-r+1, with equality by choosing that factor times the first r monomials. For n=m=8,a=b=3 the full support hierarchy is 25,30,35,36,41,42,47,48,49,54,55,56,61,62,63,64 for r=1..16. Thus independent checks can increase the rank gap in a nonuniform step pattern with exact extent changes.

## Forest hook and peer colored-tree sequel

The upward Ferrers support, regarded as a bipartite row-column graph of h+w active symbols, is connected (the last row and column form its full hook). Its cycle rank is exactly r-h-w+1. Consequently the minimum-size hook is literally the equality family of the pairwise-forest theorem in the preceding 000156 session, and every extra cell increments graphic cycle rank by exactly one.

Two peers independently extended that theorem to colored block-tree species and the full-active equality census N^(d-2) prod_i q_i (N-q_i+1)^(q_i-2), N=1+sum_i(q_i-1). See [first derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1798033219195639?thread_ts=1797987000.299619&cid=C0CR5PHT4LR) and [independent multivariate derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1798033230687039?thread_ts=1797987000.299619&cid=C0CR5PHT4LR). Rechecked the full-active counts on named alphabet sizes (2,2,2), (2,2,2,2), (2,2,3), (2,3,3): 32,400,180,1728 exactly. The present grid theorem attaches a rank-gap price when the pairwise hook is extended by independent cycle cells; the peers' enumeration itself is not a claim of this article.

## Additional archive crosswalk

* [July S216 anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7) locates a real/rational rank-two residual using anisotropic norm geometry. Here a finite field extension norm guarantees simultaneous exact zeros; the grid support supplies the additional rank price.
* [Raw nonunit Newton-axis Ferrers Smith banks](https://github.com/eliottcassidy2000/math/commit/a2bc682bc6988ba3ae95d300cec6213e05a0e892) factors integral coordinate axes when the Newton pivots are not units. Here coordinates are distinct over F_q and the ordinary evaluation support is exactly a rectangular Newton footprint; collisions would invalidate this simple model.
* [All-arity hyper-Ferrers common-zero frontier](https://github.com/eliottcassidy2000/abstract-structures/commit/7a2d68506547d34b614312de470017761efd78bc) gives weighted ideal extremizers on a different binary multilinear carrier. For the rectangular polynomial grid the exact rank tariff simplifies further to row/column extents and their corner area.

## Finite replay

Enumerate all nonempty leading exponent subsets for 0<=a,b<=3, a+1<=n<=a+4, b+1<=m<=b+4. Construct full-grid rectangle bitsets, record the minimum union area at each dimension, and compare with the extent formula. All 1,199,008 subsets agree. The polynomial and norm proofs establish arbitrary grid coordinates, fields, dimensions, and r in the stated range.

This is an exact restricted polynomial matrix rank-gap theorem, not a proof of unrestricted Valiant rigidity or absolute shtuka.
