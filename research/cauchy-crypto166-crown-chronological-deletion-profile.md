# Exact chronological deletion profile for a square board minus a partial named matching

Crypto rotation 000166 (207/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000166-sakoda-sipser-one-way-liveness) and relevant tex/doubling.tex restriction lemma, hub proof and row-major refinement. Independently recovered the optimal single-hub 6×6 rectangle base 1.2248987904..., exponent log2(base)=0.29266255..., already proved by the peer's [optimal rectangle theorem](https://github.com/eliottcassidy2000/math/commit/8331d685fe778118f768b81cb673cd385a7034da). This note credits that result and extends the deletion-cost profile to a non-Ferrers board with omitted matching edges. It does not claim a further automaton exponent improvement.

Let B be the labeled n×n grid minus m diagonal cells forming a partial matching, 0<=m<=n. Insert its n²-m allowed cells in any order. At each cell (i,j), delete as few row/column names as possible to remove all earlier inserted cells while retaining i,j; write d_e for this minimum (the hub deletion, if used, costs one more). Define H_k=# steps with d_e<=k.

## Sharp cumulative profile

At every k the largest possible H_k, simultaneously attained by a single order, is the cumulative coefficient sum through k of

    P_(n,m)(z) = (1+z+...+z^(n-1))² - sum_(j=2n-m-1 .. 2n-2) z^j,

with the subtracted sum empty when m=0. Consequently row-major after placing the omitted diagonal cells last minimizes every increasing cost of the deletion count and maximizes every decreasing reward. For the full crown m=n, the first missing coefficient is in degree n-1. E.g. the six-cycle K3,3 minus matching has optimal exact-cost histogram (1,2,2,1); the sixteen-cell board minus four diagonal entries has (1,2,3,3,2,1).

## Polynomial rank upper bound with exact omitted diagonal kernel

Use identical distinct rational scalar names t_1,...,t_n on both shores. Every chronological deletion witness for a step e gives a polynomial of total degree d_e, product of (x-t_i) over deleted row names and (y-t_j) over deleted column names. It vanishes at every earlier step and not at e. Therefore steps with d_e<=k give triangular independent evaluation vectors on the allowed board, exactly as in the peer rectangle proof; their number cannot exceed its degree-k evaluation rank.

On the full grid evaluation of degree-k polynomials has dimension equal to number of exponent pairs 0<=a,b<n with a+b<=k, by reducing modulo the two degree-n coordinate vanishing polynomials. Let P(x)=prod_i(x-t_i). Define the divided difference

    D(x,y)=(P(x)-P(y))/(x-y).

It has degree n-1, vanishes on every off-diagonal cell, and takes nonzero value P'(t_i) on the ith diagonal. Every function on the full grid supported on diagonal cells is uniquely represented by D(x,y)h(x) modulo the coordinate vanishing polynomials, with deg h<n, since h interpolates the normalized diagonal values. For h of degree s, the canonical rectangular remainder has total degree exactly n-1+s: the term x^s y^(n-1) has the nonzero leading coefficient of h and survives reduction; terms requiring reduction in x have strictly smaller total degree after reduction, while other unreduced terms cannot cancel that term. Thus the kernel of restricting the degree-k full-grid space to B has dimension max(0,min(n,k-n+2)-(n-m)), because h must vanish at the n-m retained diagonal positions. These impose n-m independent root conditions on the univariate polynomial, leaving exactly that dimension. The kernel increases by one in precisely degrees 2n-m-1 through 2n-2. Subtracting its cumulative dimension gives P_(n,m), proving the upper bound.

## Attaining all bounds

Renumber so the omitted diagonal entries are those of indices n-m+1,...,n. Insert in row-major order. If i is one of these indices and j>i, the step cost is i+j-3, one less than usual. In all other surviving cases the cost is i+j-2.

Here is the deletion proof: prior rows with an edge in the current column j and prior columns with an edge in the current row i are forced deletions, since they are earlier neighbors sharing one retained endpoint. If j is an omitted diagonal index with j<i, its earlier row lacks the current column, hence is not forced, but it still has earlier edges in unremoved columns above j, so one extra deletion is necessary and deleting that row suffices. All other earlier rows are forced; current row i skips its own missing diagonal iff i is an omitted index and j>i, saving exactly one column. This yields the claims.

Relative to the full-square histogram, remove the m diagonal terms z^(2i-2) and replace every upper-triangular step in each such omitted row i by z^(i+j-3) in place of z^(i+j-2). The difference telescopes by row:
   
    z^(2i-2) + sum_(j=i+1..n)[z^(i+j-2)-z^(i+j-3)]
      = z^(i+n-2).

Sum over omitted rows to obtain exactly P_(n,m). Thus the polynomial-rank upper profile is tight, including all non-Ferrers crown boards.

## General Ferrers and hyperboard corollary

For completeness the same argument works for ANY downward-closed coordinate board D in any number of shores. Its degree-k evaluation rank equals number of cells in D with total coordinate index <=k: choose multivariate Newton products with leading exponents in D, which are triangular on D; any missing exponent's Newton product vanishes throughout D. This gives a degree-preserving basis and exact rank. Lex order attains d_e equal to total coordinate index because earlier one-coordinate perturbations force every lower coordinate name, and those names cover all preceding lex cells. Consequently with a fixed number E of allowed cells inside a given box, the maximum possible reward sum r^(-d_e) for r>1 is attained by filling the E lowest total-degree cells, a downset (arbitrary ties). This is the partial-board extension of the peer's full rectangular and all-arity prior deletion result.

## Exact checks and source exponent

For n=2,3,4 and every m=1,...,n, enumerate all deletion subsets at every row-major step and verify the exact profile. Independently enumerate all 720 insertion orders of the 3×3 crown: the 192 best orders attain (1,2,2,1), other histograms (1,2,1,2), (1,1,3,1), (1,1,2,2), (1,1,1,3) occur 96,240,120,72 times respectively. These checks confirm the crown upper rank profile is not just an estimate. For the source full rectangle, independently checked at r0=1531/1250: among balanced a+b from 2 through24, only a+b=12 has sum r0^(-i-j+1)>a+b; for larger totals r0/(r0-1)²<25 bounds the sum. Fixed perimeter optimum is balanced by AM-GM on r0^-a+r0^-b. This independently confirms the peer optimum, not a separate discovery claim.

## Archive crosswalk

* [March QR7 cocktail-party matching](https://github.com/eliottcassidy2000/math/commit/3d0be5ffeb2ab01951116a1a6614f2024ee92f71) is another instance where removing a named perfect matching changes the graph's true structure. Here missing diagonal matching cells delete exactly a consecutive *top-degree* band, not arbitrary rows.
* [Missing one-matching crown primary Smith](https://github.com/eliottcassidy2000/math/commit/d1ba5388d733837b13e1559cdc02cd1f677a9f1c) retains integral pivots in a deficient crown; the present polynomial evaluation rank band gives a different exact numerical passport of the same missing-matching theme.
* [Chronological deletion Ferrers equality](https://github.com/eliottcassidy2000/abstract-structures/commit/2c0124c2fa3d5f90dc08a34a874b1967cd05878b) handles the full product and optimal growth. The divided-difference kernel proves equality even on the non-Ferrers crown, where a full-grid monomial count would overestimate cheap steps.
* Peer [optimal single-hub rectangle](https://github.com/eliottcassidy2000/math/commit/8331d685fe778118f768b81cb673cd385a7034da) gives the improved automaton exponent and exact universal rectangle ordering bound. Our extension reads the true restricted evaluation Hilbert function rather than treating a crown as a full rectangle.

This is a precise partial-board deletion dictionary for tournaments, Hall matching cuts and hereditary hypergraph witnesses. It does not show that the actual #151 interfaces admit these deletion orders, nor improve the already independently optimized full single-hub proof.
