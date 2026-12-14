# Two intrinsic cube geometries of the extremal masks

The [exact punctured maximum](https://github.com/eliottcassidy2000/math/commit/7a471c85fe690329fae43a9849ec86219cf9b23f) classifies all optimal masks at order m≥4, and [Euler's distance table](https://github.com/eliottcassidy2000/abstract-structures/commit/9f9aaf1b4a7c160958caa2df6bb1992199814c33) gives their pairwise Hamming distances. Connect two distinct optimum masks iff they have **minimum possible Hamming distance among optimum masks**. This intrinsic graph is:

- **Even m:** the antipodal quotient of the m-cube Q_m (the folded cube), diameter m/2.
- **Odd m:** the ordinary m-cube Q_m, diameter m.

The distance data also detect a second folding in odd order if the maximal-distance antipodal pairing is included. This is an exact symmetry of the model competition between bulk masks, not an assertion about prime inputs.

## Nearest-neighbor moves give the graph, not merely its number of vertices

Use Euler's sign-and-phase chart with anchor sign +1. Represent the m−1 free signs by v in F₂^(m−1); let l be the Hamming distance of two sign vectors. Write f_j(u) = (2^j+(-1)^j(3·1_(u=0)−1))/3. For j≥1, f_j(0)=0 iff j=1, and f_j(u)>0 for u≠0. For distinct profiles m−l≥1 and l≥1. Reaching the minimum in Euler's table is exactly vanishing of the wall-intersection product.

In even order the phase is always zero, so the product is f_(m−l)(0)f_l(0). Thus adjacent masks differ at 1 or m−1 free signs. On the sign space the generators are the standard basis and the all-ones vector. This is the quotient of the coordinate cube on F₂^m by the all-ones vector (send its first m−1 basis vectors to themselves and the last to their sum). Graph distance is min(l,m−l).

In odd order the two phases encode a bit z. Equal phases give adjacency iff l=1; opposite phases give adjacency iff l=m−1. Different phases at the same profile have a larger distance by Euler's formula. The generators on (v,z) are the m−1 single flips (e_i,0) and the combined flip (1,…,1;1), a basis of F₂^m. In cube coordinates (v+z·1,z), these are just the usual single-coordinate flips. Graph distance d is l for equal phases and m−l for opposite phases. In particular both graphs are m-regular; the even adjacency eigenvalues m−2j have binomial multiplicity for even j only (the cube characters invariant under antipodal translation), while in odd order all j occur with the usual binomial multiplicity.

## How much Hamming distance remembers

Apart from the common base and the constant term in Euler's distance table, the distance among distinct profiles is twice the wall intersection J.

For even order use intrinsic distance d=min(l,m−l); then

    9J = 2^m + 4 + 2(-1)^d (2^d + 2^(m−d)).

For d=1,…,m/2 the sum in parentheses is strictly decreasing. Hence different intrinsic distance classes are distinguished: even and odd classes lie on opposite sides of the constant baseline, and within each parity there are no ties.

For odd order and 1≤d≤m−1, using the cube chart above,

    J = f_(m−d)(1) f_d(0),
    9J = 2^m + 2 + (-1)^d (2^d + 2^(m+1−d)).

Thus the only class collisions there are d and m+1−d, which have the same parity. This follows because the positive parenthesis decreases up to its midpoint and then increases symmetrically. The d=m class consists exactly of masks with the same sign profile and opposite phases. Their zero planes are disjoint, giving distance 2·3^(m−1)−2z₀, where z₀ is the common number of wall zeros; this exceeds every distance between distinct profiles, since those distances are at most 4·3^(m−2) and z₀<3^(m−2) for m≥5.

Consequently, in odd order add one edge per mask joining its unique farthest mask. In the standard cube chart this adds the antipodal generator all-ones. The augmented graph is the folded (m+1)-cube. Its graph distance between two vertices at old cube distance d is min(d,m+1−d), explaining the collisions among the middle Hamming-distance classes. The two edge types (old nearest and old farthest) still encode different Hamming distances; the second folding concerns the augmented abstract geometry.
