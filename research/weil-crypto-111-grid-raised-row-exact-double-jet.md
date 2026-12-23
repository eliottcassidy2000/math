# Exact double-jet budget along a raised row segment

Session 111. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000111-even-mansour-grover-optimal/README.md). Independent geometry.

Generalize session 110 from a single raised corner to any k marked crossings on one row (k≤b) of an a×b transverse grid, a≥b. Base mult r, raise those k points to r+2. Let d_j=rb+j(a−b), j=0..r, as before. The exact penalty Hilbert series is

**[(1+z) Σ_j z^{d_j}+z^(rb+k)]·(1−z^k)/(1−z)^2.**

This is a row-strip result for arbitrary marked positions on that one row, not necessarily consecutive.

## Two levels of coefficient interpolation

Use local coordinates A,B at each grid point. A vanishes on the common row, B is a tangent coordinate along it. In degree D the generator A^j B^(r−j) has coefficient degree ℓ_j=D−d_j. Its order-r leading values at the k marked points have rank min(k,max(0,ℓ_j+1)): restrict the coefficient to the row and evaluate as a univariate polynomial. The leading tangent monomials are named by j, so these ranks add independently.

To examine order r+1 in the kernel of the leading map, the coefficient must vanish at all k points. Its A-normal first derivatives there have a space of dimension α(ℓ)=min(k,max(0,ℓ)); multiply the common row line by a degree-(ℓ−1) form and interpolate along the row. Its B-tangent derivatives have dimension β(ℓ)=min(k,max(0,ℓ−k+1)): the row restriction is divisible by the product of k selected point factors, and its derivatives at those roots are their nonzero derivative weights times a polynomial of degree ℓ−k. If β>0 then ℓ≥k and the normal derivatives can independently be adjusted arbitrarily using the row factor. Thus the normal and tangent derivative spaces decouple, without assuming parallel lines.

The order-(r+1) monomial with A exponent j receives the tangent derivative of generator j and the normal derivative of generator j−1. Since a≥b, ℓ_(j−1)≥ℓ_j. Whenever the tangent contribution is nonzero the normal contribution from the previous generator is already the full k-dimensional space. Hence every tangent term except the first j=0 is absorbed by its predecessor. The exact total penalty rank is
Σ_j [min(k,max(0,ℓ_j+1))+α(ℓ_j)] + β(ℓ_0).
Taking geometric series yields the displayed formula. Eventual rank k(2r+3) is the correct local length increase.

## A genuine two-rail entrance example

a=7,b=3,r=2,k=2, d=(6,10,14). The first and normal jet ranks enter for each j with increments 1,2,1 at d_j,d_j+1,d_j+2. The first tangent branch adds two extra unit increments at degrees8 and9. Thus all fourteen jet checks have precise entrance degrees, with coefficients superposing across generators. The k=1 formula reduces exactly to session 110.

## Connections

The old Rule90 overlapping triangles now have a thick row strip, with a concrete predecessor absorption property rather than mere support overlap. The pair-of-pants tangent/normal split, staircase Zeckendorf row lifetimes, and signed tournament 3+1 register join the peer relaxed-rectangle jet budget in an exact two-order raised-grid calculation. When the marked row belongs to the smaller shore (a<b), some contributions overlap with partial rank on BOTH sides; this is the next mixed-direction frontier, not covered by the stated simple series.
