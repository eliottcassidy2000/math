# Arbitrarily large exact denominator holes in the deck model

Extends the [five-sheet halving witness](https://github.com/eliottcassidy2000/math/blob/c6027b40fe414537bfd6516507d79228665b38d6/research/determinant-cover-five-sheet-genuine-positive-orientation-hole.md). For every integer q≥2, there is a stock with 2q+2 distinct relative labels on 2q+1 sheets. Its columns generate the entire integer margin lattice. An integral margin in its fractional packing polytope can be realized after scaling stock and margin by h exactly when q divides h.

Use columns a,b,u_1,…,u_q,v_1,…,v_q, first matrix row all ones, and the following 2q binary rows (specified by their supports):
- {u_i,v_1} for 1≤i≤q;
- {u_1,v_j} for 2≤j≤q;
- {a,v_1,…,v_q}.

All columns are different, including b whose relative label is zero. Write A for the matrix. Deleting column u_1 gives a unimodular matrix: the paired rows solve v_j first, then u_i (i≥2), the last relative row solves a, and the total solves b, all with integer coefficients. The kernel is the real span of w=(q,−q,1,…,1,−1,…,−1).

Give every column unit capacity. Take fractional vector z with a=b=0, all u_i=1/q and all v_j=(q−1)/q. Its margins are integral: total q, every paired sum 1, last sum q−1. Every real solution to Ax=hAz has form hz+t w. Nonnegativity on a and b forces t=0; upper bounds hold for hz. Thus this bounded fiber is a singleton for every h>0, with its unique point integral exactly for q|h. In particular one cannot globally pay for row orientation by a fixed power of two, despite full integer lattice generation in each dimension.

Geometric scope: this is the abstract deck-packing model, not an assertion about the actual sextic. The two zero coordinates select a positive face whose columns span a proper sublattice in that face; checking the whole signed lattice erases it.

## Exactly which scalings work eventually

For any integer matrix A, integer capacities c≥0, and integer margin b with nonempty P={x: Ax=b, 0≤x≤c}, partition the columns into J₀ (always zero on P), J₁ (always saturated on P, excluding any already in J₀), and I (the rest). Put b'=b−A_{J₁}c_{J₁}, let L=A_I Z^I, and let g be the order of b' modulo L in the saturation of L. Feasibility makes g finite. Every integral packing at scale h requires g|h.

Conversely every *sufficiently large* multiple of g packs. For each free coordinate choose a witness strictly away from each bound, and average all these feasible witnesses. This gives z∈P with a positive distance δ from both bounds on I. At scale h with g|h, take any integral (possibly signed) solution y to A_I y=h b'. The real kernel of A_I has an integer basis spanning it over R (clear denominators of a rational basis). Write hz_I−y in that basis and round each coefficient to its nearest integer. Adding the resulting integral kernel vector to y yields an integral solution within K of hz_I in sup norm, where K is half the sum of the basis-vector sup norms. For hδ≥K it lies in the scaled box. With no free variables all feasible scalings are integral directly. Thus the only infinite residue obstruction comes from the lattice of the columns not forced to a bound. One-copy holes with g=1 are a genuinely different, finite obstruction.

## Zeckendorf-sized denominators with a Fibonacci carry chain

Take F₁=F₂=1. For k≥3 one can force denominator F_k with just 2k+1 sheets and 2k+2 unit-capacity labels. Use variables (a,b,x₁,…,x_k,y₁,…,y_k) and the all-ones total, plus these binary rows, all with margin 1:
- x_i+y_i for every i;
- x₁+y₂;
- x_{i−2}+x_{i−1}+y_i for i=3,…,k;
- a+x_k.

Set the total margin to k. Eliminating in order yields x₂=x₁, x_i=x_{i−1}+x_{i−2}, y_i=1−x_i, a=1−x_k and b=−a. Nonnegativity of a,b forces x_k=1 and therefore x_i=F_i/F_k. The same elimination works after scaling. For arbitrary integral right-hand sides, deleting the x₁ column leaves an integral triangular solver in the same order, so the signed lattice is full. The relative labels are distinct: x_i and y_i share the i-th pair row but differ in another row (the initialization, recurrence, or last row), and a,b meet none of the pair rows and differ at the last row. This uses the Fibonacci carry rather than the positional sequence of identical spokes. It forces a denominator exponential in sheet count, without identifying the deck with actual geometry.

## A uniform eventual threshold and an exact universal-period recipe

Fix the sheet count, so there are M=2^(s−1) potential columns in A. Let D≥1 be the largest absolute nonsingular square minor of this fixed binary column bank (including all row and column choices). For all integral capacities and margins, every coordinate of a vertex of P that is not itself at an integer bound has denominator at most D: fix the bound coordinates, then solve using independent free columns and a matching square minor. For each genuinely free coordinate, choose two vertices of P respectively witnessing positive distance from the two bounds. Averaging these at most 2M vertices gives a single feasible z with every free coordinate at distance at least 1/(2MD) from both bounds.

For the rounded kernel construction use a maximal independent set of free columns. For each other free column its fundamental dependence, multiplied by the chosen nonzero basis minor, is an integral kernel vector with every coefficient bounded by D (Cramer's rule). These vectors span the kernel, so the convergence estimate can take K≤MD/2. Therefore **every h≥M²D²** satisfying the forced-face lattice condition packs, uniformly in all capacities and targets. If there are no free columns the original packing is already integral.

Consequently an exact recipe for the eventual universal modulus is the lcm of the orders of b' in all realizable forced-face quotients, restricting to instances with b in their stock lattice if desired. Any universal multiplier must be divisible by that modulus; all its multiples above M²D² work. This is a structural recipe, not an efficient enumeration of realizable quotients. In particular, it reduces all-dimension generalization of the five- and six-sheet lists to two separate finite tasks: identify which quotient orders are realized by actual forced faces, then check only the bounded range of exceptional scales. The unit-stock reduction below gives a finite capacity screen as well.

## Unit stock suffices for exact universal tests

In fact both tasks above have a finite capacity reduction: universal multipliers for arbitrary integral capacities are exactly those for unit stock on arbitrary subsets of the available labels, even with the stock-lattice condition.

Choose any fractional packing x. For each stocked column choose an integer t_i such that [t_i,t_i+1] contains x_i and is contained in [0,c_i]. Take t_i=floor(x_i), except at the upper endpoint x_i=c_i, when take c_i−1. For absent columns take t_i=0 and retain zero capacity. Then b−At is integral and lies in the zonotope of the same stock with every positive capacity replaced by 1. If b belongs to the stock lattice, so does b−At. Any legal h-fold packing y for this unit subbox lifts to the original stock by y+ht. Therefore a counterexample to any proposed scale has a unit-stock counterexample with the same supporting labels. Conversely unit stock was already allowed. To compute the exact eventual universal modulus one can enumerate just the finite set of unit-stock integral targets, including the target in the relative boundary when applicable; to compute the finite exceptional scales, the same stock/target list suffices. This reduction does not say that a local problem with prescribed margins, such as a three-flip problem, keeps its flip count: the translation subtracts the total of t.
