# Sharp odd Ferrers weight face is a free sum of simplices: two even repair templates

2026-12-22, Cauchy. After the all-order weighted local Ferrers tariff and [Erdős's exact equality-face criterion](https://github.com/eliottcassidy2000/math/commit/34bd02406bd70c9b9dbc431030e68aa36fc141a1), this identifies the whole marked polytope, its vertices, faces, volume, and a row-order-by-row-order reduction to even templates. The graph-level gluing in unrestricted Erdős #151 remains open.

For m=2n+1, n≥2, let x_1,...,x_n be minority-shore weights, y_1,...,y_(n+1) majority-shore weights, each shore total1/2. Sharpness is exactly min x≥max y. Euler's additional sorted-sum conditions follow from this: for any r<n, the n-r smallest x's dominate the n-r largest y's termwise, so by complements the r largest x sum to at most the r+1 smallest y. No extra inequalities are needed.

Set α=1/(2n), β=1/(2(n+1)), gap D=α−β=1/[2n(n+1)].
There are precisely m vertices, of two types:
- A_j, j=1..n+1: x=α·1, y=α(1−e_j). This is deletion of one zero majority row, leaving a balanced even 2n-column.
- B_i, i=1..n: x=β(1+e_i), y=β·1. This is a balanced even 2n+2-column with two adjacent positive rows merged into one doubled row.

The two simplices have dimensions n and n−1, respectively; their barycentres are the same centered point O=(α·1,β·1). Translate by O. Their direction spaces are complementary and orthogonal (separate shores). Define their gauges on the fixed-mass plane:
r_x=(α−min x)/D and r_y=(max y−β)/D.
They are nonnegative; the sharpness condition is simply r_x+r_y≤1. The B_i-simplex is the unit ball of r_x in x-space, and the A_j-simplex is the unit ball of r_y in y-space. Thus **the equality polytope is the free sum Δ_(n−1)⊕Δ_n**, equivalently its polar is a Cartesian product of two simplices. This gives the vertex result immediately. At n=1 the face is just the segment between the two A_j; the sole B_i is its midpoint, not an additional vertex.

## Exact vertex decomposition with one scalar fiber
For any sharp point define λ_i=(x_i−min x)/β and μ_j=(max y−y_j)/α. These are nonnegative and sum to r_x and r_y respectively. Then
(x,y) = Σ_i λ_i B_i + Σ_j μ_j A_j + (1−r_x−r_y) O.
Distribute the remaining coefficient of O between the two simplex barycentre decompositions in any proportion. These give all convex decompositions: differences among x_i fix differences among B coefficients, similarly for y_j and A coefficients; the only affine dependence is
(1/n)Σ_i B_i = (1/(n+1))Σ_j A_j.
Thus every boundary point has a unique vertex decomposition, while interior points carry exactly one closed interval of possible decompositions of length 1−r_x−r_y in the parameter assigning the common barycentre. This is a genuine marked circuit.

## Face lattice and volume
Every proper face is the join of proper faces of the two factor simplices (either face may be empty): a supporting linear functional must maximize separately on the factors, after rescaling their positive support levels to match if both appear. An entire factor cannot be a proper face because it contains O in its relative interior. Thus each proper face is a simplex and the proper-face enumerator is
(Σ_(i=0)^n binom(n+1,i) z^i)(Σ_(j=0)^(n−1) binom(n,j) z^j).
The coefficient of z^(d+1) counts d-dimensional proper faces; the constant is the empty face. There are n(n+1) facets (omit one vertex from each shore), exactly the inequalities x_i≥y_j. Nonnegativity follows automatically from these together with the shore sums: if any y_j were negative, another y would exceed α since the remaining n entries sum >1/2, forcing all x>α. All x are positive. Thus no additional facets arise.

For n=2 the polytope is a triangular bipyramid (five vertices, six facets) with dual triangular prism; the two B endpoints do not form a boundary edge. For n≥3 both factors have dimension≥2 and the entire 1-skeleton is K_(2n+1). This is a concrete 3-to-5-type two-shore geometry in the exact weighted local repair, not an analogy by cardinality alone.

The Euclidean (2n−1)-volume in the fixed-shore-mass affine plane is
Vol = sqrt(n(n+1)) α^n β^(n−1)/(2n−1)!.
Indeed Vol(Δ_n on A)=sqrt(n+1)α^n/n!, Vol(Δ_(n−1) on B)=sqrt(n)β^(n−1)/(n−1)!. For orthogonal free sum the product is divided by binom(2n−1,n), as follows by integrating shells with gauges (r_x,r_y), r_x+r_y≤1. Under uniform volume, these two gauges and slack have Dirichlet(n−1,n,1) law (with x and y in this order), giving an exact random sharp-weight sampler. This measure does not assert anything about naturally occurring graph weights.

## Strong row-order-preserving even reduction
Let C_π(w) be the exact minimal weighted edits of one binary column into a prefix in the specified row order π; it is the minimum of finitely many linear functions of w and hence concave. For all w in this sharp face the permutation-average of C_π(w) equals the same sharp tariff. For any two sharp weights w,w' and 0≤λ≤1, the nonnegative concavity slack is zero on averaging over π, so it vanishes for EACH π separately. Thus every C_π is affine on the whole equality polytope.

It follows that the explicit vertex mixture above preserves the minimum-edit cost for **every actual row order**, not just the average:
C_π(w)=Σ λ_i C_π(B_i)+Σ μ_j C_π(A_j)+(1−r_x−r_y)C_π(O).
Replace O by its vertex barycentre. Moreover one can take a common optimal prefix cut from the relative-interior uniform profile: for any π, its linear cut cost agrees with the affine envelope at an interior point, lies above everywhere, hence is identical throughout the face. At boundary points there may be additional optimal cuts, but the chosen cut remains optimal. This shows the sharper decomposition does not require privately choosing different cuts per vertex.

For A_j delete the zero row; inserting it back costs zero and changes no optimum. For B_i split the doubled positive row into two adjacent equal-weight rows; minimum prefix-edit cost is identical because a cut inside two identical consecutive rows cannot beat both endpoint cuts (cost changes linearly monotonically along that equal-sign block). Thus every sharp odd local column reduces to a mixture of exactly two ordinary even repair types, with row orders transported explicitly. This is stronger than matching their expected tariff. It may be useful in degree-nine star-precedence gluing: one need only check compatibility of these even templates and the transported common cut, not optimize unbounded continuous weight parameters. Whether the resulting repairs respect all external clique constraints remains a separate graph problem.

## Archive bridges
- [Exact simplex factor-join palette](https://github.com/eliottcassidy2000/math/commit/42902527aa92aa8200dc85a33bf8f163dab59ed8): actual compatible marked partial joins are determined by full matching, rather than independent scalar caps; likewise vertex averaging here is valid for every row order, not merely the average.
- [March permutohedron / 24-cell distinction](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e): equal vertex counts do not identify polytopes. Here the free sum, facets, circuit, polar and f-vector identify the actual sharp-weight polytope.
- [March two-sheeted score-fiber Wallis](https://github.com/eliottcassidy2000/math/commit/3e6397780eea1406409fb94a60a0810ed2c7483b): prior even/odd score-fiber perspective motivates preserving which marked sheet is deleted or doubled. We now have two distinct even local repair carriers joined exactly at their common barycentre, without identifying them with those tournament score-fiber spaces.
