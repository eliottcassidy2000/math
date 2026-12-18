# Sharp distinct-chart erasure bank on a scaled equidistant board

Extend [the shared-anchor bank](https://github.com/eliottcassidy2000/math/blob/c3664696c127563aa281ab95f6a5c96e76a45a33/research/absolute-shtuka-single-anchor-local-chart-bank.md) from clean reads to erasures. This is an interpolation test at one prime, not global shtuka descent. No duplicate physical chart is used.

Let x_i=pi^s u_i, s>=1, with n marks u_i distinct modulo pi. Let b>=2 be chart size, r=n−b>=1, and assume n>=2r+2. For up to E erasures with 0<=E<=r+1, the exact minimum is **r+1+E** physical b-site charts. For E=1, the same minimum holds already when n>=2r+1. This is sharp even if all raw site values are integral.

## The erasure test is a basis in residue polynomials

Use the top-coefficient pairing in R[T]/P, P the product of all marked roots. The constraints from chart C correspond to polynomial vectors T^j P/P_C for 0<=j<b: pairing with the full interpolant reads top coefficients of its remainder modulo P_C, in a unimodular basis. A bank infers all tests exactly when its generated lattice equals the full constraint lattice. For integral raw reports, include all singleton-chart generators on both sides.

In the normalized variable U=T/pi^s, remove the common factor pi^(sr). The chart rows are pi^(sj) U^j f_C(U) where f_C=prod_(i not in C)(U-u_i) is monic of degree r. The full constraint lattice has basis 1,U,...,U^r, then pi^(s(i−r)) U^i for r<i<n. For the first r+1 basis directions, take the r-fold complements obtained by omitting one point from a fixed r+1-set: their evaluation matrix on that set is diagonal with unit entries. The remaining rows from any one chart give the rest by monic triangular elimination. Conversely every indicated row belongs to this weighted lattice.

Reduce in this full lattice modulo pi. Only the j=0 row of each chart contributes to the first r+1 slots. Each j>0 row supplies its own high slot with coefficient one and has zero coordinates in the other slots (each lower monomial gained a factor pi); thus one chart already suffices there. The singleton raw-report rows also have zero low coordinates, since their normalization carries pi^(s(b−1)). Therefore a bank succeeds if and only if its f_C reduce to a spanning set of k[U]_(<=r). After E erasures at least r+1 charts must remain, proving the lower bound.

## A sharp bank with two disjoint anchor sets

Take disjoint sets A,B of r+1 residue marks each. The r+1 complements A minus one mark give a basis of degree-r polynomials. Add E complements B minus one mark, with distinct omissions v; their coordinates in the first basis are their evaluations on A, up to nonzero row factors. Before those row factors the new columns have entries

    f_v(u) = prod_(w in B)(u−w)/(u−v),  u in A.

After another nonzero row scaling this is a Cauchy matrix. Every square minor is nonzero because all selected u and v are distinct and no u equals a v. Replacing any E or fewer first-basis directions with the same number of surviving new columns is therefore invertible. Equivalently any r+1 surviving columns form a basis. For E=1 it suffices to add one complement of size r disjoint from A: its evaluation is nonzero everywhere on A, which gives the same replacement test.

Example: for n=6 and b=4, take A={0,1,2}, B={3,4,5} after normalization, over p>=7. With two erasures, use the three complements from A and two from B, five physical charts total; any three survive as a sufficient bank. The rank argument shows four cannot suffice. This is an actual marked erasure code, not an assumption that each coefficient can be chosen independently of its chart.
