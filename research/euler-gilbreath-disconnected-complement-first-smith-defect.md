# Disconnected crown complements: an anchor matrix, and the first three-color defect

The [connected-complement slope theorem](https://github.com/eliottcassidy2000/math/blob/bae43dc4041fc70e4ca1879c8af94ad746597fb3/research/gilbreath-crown-connected-complement-rank-many-color-zero-frontier.md) leaves a precise next question: what replaces union-find when the unmarked region is disconnected? The answer is an integer matrix on the connected components. It can carry torsion, already at five sites.

Let A be the read set, U its nonempty complement, and construct the slope graph using unit-transfer edges entirely inside U. If it has g components, choose one inventory u_j per spatial component of U. For each inventory u, form its vector v(u) in Z^g by adding one for every named slope (i,k) with 1≤k≤u_i, in its slope-graph component. Define E to have rows v(u_j)−v(u_0) for j>0. Then over every field

    rank(reads_A on ker M) = |A|−g+1+rank(E).

Moreover the nonunit, nonzero Smith factors of the read map are precisely the nonunit, nonzero Smith factors of E.

## Integral reduction

Additive functions on all inventories have a presentation by a constant and the mK slopes, with the one primitive common-slope gauge. The marginal lattice is saturated, so these functions are the full integral annihilator of ker M. Restrict additive functions to U. Change the target rows within each spatial component to one anchor value and differences on a spanning tree; this is unimodular. Every tree difference is a difference of two named slopes. These differences impose exactly the slope identifications from the full graph: any extra adjacency difference is the sum along the spatial tree path, over the integers. Gauge away one common slope, use slope differences as unit pivots, and subtract the first anchor row from the others. The remaining first anchor is a unit pivot on the constant. The residual map is E with one column dropped, which is equivalent to E with a zero column omitted because each row sums to zero.

Finally, if L is the full inventory lattice, K0=ker M, and L_U is the lattice supported on U, then the read cokernel is L/(K0+L_U). This is also the cokernel of L_U→im M, the transpose of the additive restriction just used under integral bases. Thus both maps have identical nonzero nonunit factors. The rank formula follows either from the same exact sequence over a field or from the dimension of the supported additive functions.

## Five sites already give a factor 2

For m=3,K=5, read precisely 023, 041, 122, 131, 302, 401. In the degree-two monomial basis ordered 002,011,020,101,110,200, take the signed hexagon polynomial with coefficients + at 210,102,021 and − at 201,120,012. The read matrix is

    [ 1 -1  0  0  0  0 ]
    [ 0  0  1  0  0  0 ]
    [-1  0  1  1 -1  0 ]
    [ 0 -1  0  0  1  0 ]
    [ 0  0  0 -1  0  1 ]
    [ 0  0  0  0  0 -1 ]

Eliminate the unit in column 3 and the last two rows. The three surviving two-entry rows on columns 1,2,5 have determinant of magnitude 2 and a unit two-minor. Thus the factors are 1,1,1,1,1,2, not just a rational rank change. At K≤2 the three-color kernel vanishes; at K=3 every entry of the single hexagon column is 0 or ±1. At K=4 every row of the three-column hexagon read matrix is zero, a signed singleton, or a difference of two distinct coordinate functions. All such rows form a transpose of a reduced directed incidence matrix (add a ground vertex for singletons), which is totally unimodular. Hence K=5 is the first three-color width with a nonsaturated coordinate read.

This distinguishes a disconnected *complement* from a disconnected marked shore. The former can support anchor torsion, whereas zero closures have connected complements and cannot. It does not settle the many-color capacity or the prime-gap problem.
