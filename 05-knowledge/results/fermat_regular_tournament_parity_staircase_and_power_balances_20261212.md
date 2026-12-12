# Regular tournament staircases: identical integral forms, different boundaries and limits

## The odd–even–odd step

Let A be the skew ±1 adjacency matrix of a regular tournament on n=2m+1 old vertices, 1 meaning that the row vertex beats the column vertex. Add an ordered pair x,y. The new tournament is regular if and only if its alternating matrix in the old,x,y basis is

    B = [ A    u   -u ]
        [ -uᵀ  0    s ]
        [ uᵀ  -s    0 ]

where u_i ∈ {−1,+1} and s = sum(u_i) ∈ {−1,+1}. The old rows require opposite contacts to the two tips, and the x row forces s. Conversely these conditions give zero row sums. Thus the marked transition has exactly 2 binom(2m+1,m) possibilities. The intermediate tournament on old+x is near-regular, with deviations ±1 in outdegree minus indegree.

Set w=x+y. It pairs trivially with every old vector and B(x,w)=s. The integral change of basis
    j_u(v)=v+(uᵀv/s)w
puts the old form orthogonally to the new plane on x,w. The change is unimodular (a shear after replacing y by w); the plane is a unit alternating block J. Therefore B is congruent over Z to A ⊕ J. This is stronger than equality of dyadic Smith profiles.

For a tower starting from a singleton, every odd stage has Smith form consisting of 2m unit factors and one zero; its radical is the all-ones vector r. Every even intermediate stage is unimodular: any integral complement to r on the odd board is unimodular, and B(r,x)=s lets us split off another unit plane by a shear. Thus every even stage has determinant 1, and every vertex-deleted principal minor of every odd stage has determinant 1 as well (the complementary coordinate sublattice to r maps isomorphically to the quotient).

## Local splitting is not compatible with the natural inclusions

The true induced-subtournament map sends the previous radical r to the old sum, which pairs to s with x, so it is not radical-preserving. No splitting identifying the old summand pointwise with the actual old vertices can be orthogonal. The exact correction is a rank-one map: j_u(r)=r+w is the next radical.

For the ordinary vertex-inclusion colimit the pairing has zero radical: a finitely supported radical vector would have to be a multiple of the all-ones vector on every sufficiently large odd stage, including one strictly larger than its support. By contrast, the modified colimit using the j_u maps has one surviving radical and is the orthogonal direct sum of that line and countably many unit planes. Both colimits have the same finite objects and even the same finite forms; their transition maps decide the result. This is an integral toy obstruction for keeping markings under comparison, not a construction of an absolute shtuka.

## The infinite orientation is not determined either

A generic limit can be constructed while keeping exact finite regularity. List the extension requests (a finite set F of vertices and one desired contact sign per vertex) and meet each after all its vertices exist and m≥|F|. Any prescribed signs on that many vertices extend to a sign vector u with m or m+1 plus signs. The new x is the witness. A fair schedule gives the one-point extension property of the countable random tournament (uniqueness follows by back and forth).

For a nongeneric limit, pick a,b in the initial triangle and demand u_a=u_b at every later step; this is feasible already at n=3. All later tips see a,b identically. At most the third vertex of the starting triangle can distinguish them, so at least one of the two asymmetric contact patterns has no witness. This rules out the extension property. The two nonisomorphic limits have identical finite Smith profiles and exact regularity at each odd stage. Taking just the odd or just the even stages of *one* tower does not change its induced union: both are cofinal.

## An L and two hypotenuse layers

Write the staircase as triples x,y,z≥0 with x+y+z=M. The complement of the translated smaller staircase x,y≥1 is x=0 or y=0. The L maps piecewise bijectively to z=0 or z=1:
- (0,y,z) ↦ (z,y,0);
- (x,0,z) ↦ (x−1,z,1) for x≥1.

Both boundaries have 2M+1 cells (M≥1). But their total z-heights are M² and M, respectively. The equality is an unmarked cell count, not equality as marked height profiles.

## Consecutive vs freely chosen power sums

Put N=n(n+1) and center two adjacent blocks of lengths n+1 and n at the last entry t of the longer block. The equation becomes
    t^k = 2 Σ_{j odd, 1≤j≤k} binom(k,j) t^(k−j) Σ_{i=1}^n i^j.
For positive t dividing by t^k gives a strictly decreasing RHS from infinity to zero. For k=1,2 the pivot is exactly kN. Consequently the first entries are n² and n(2n+1), respectively. This gives both infinite families in the prompt. For fixed k≥3 the unique positive real pivot is
    t = kN + (k−1)(k−2)/(12k) + O_k(1/N).
Indeed, after dividing by t^(k−1), use t≥kN, Σ i³=N²/4 and bound the odd j≥5 terms by O_k(1/N). It follows first that t=kN+O_k(1) and then the displayed expansion. The constant cannot be integral: integrality would give k | 2. This elementary asymptotic is only a fixed-k obstruction for sufficiently large widths, not an all-width exclusion. For the latter see [Felten–Müller-Stach](https://ems.press/content/serial-article-files/45539?nt=1#page=2) and the independent [dyadic treatment](https://github.com/eliottcassidy2000/math/blob/7314abc0b2def4d85dc17b50fdf3999ef868788d/research/staircase-power-balances-dyadic-exclusion-and-parity-covers.md).

Distinct positive free bases do give the k-term vs (k−1)-term sequence through k=7. Exhaustively minimizing the largest base (identify each side with an increasing subset of [1,B], bucket by the exact power sum, require disjointness) gives:

| exponent | longer shore | shorter shore | common sum | least B |
|---|---|---|---:|---:|
| 2 | 3,4 | 5 | 25 | 5 |
| 3 | 1,5,9 | 7,8 | 855 | 9 |
| 4 | 2,3,5,12 | 4,9,11 | 21458 | 12 |
| 5 | 1,5,10,13,14 | 8,9,11,15 | 1012243 | 15 |
| 6 | 2,6,7,9,16,17 | 1,10,11,13,18 | 41610595 | 18 |
| 7 | 6,10,12,15,17,18,20 | 2,5,7,9,11,22 | 2519529824 | 22 |

This makes no existence claim for all exponents. Scaling gives infinitely many identities at each witnessed exponent, which is logically different from unbounded exponent.

## The planar parity test

On a *single circle*, every vertex has at most two distinct unit-distance neighbors (intersect with the unit circle centered at the vertex). Thus a circular placement retains at most five edges of K5 and six edges of K3,3. Scaled regular pentagons and hexagons attain these limits, the hexagon with alternating shores. Equality forces C5 and C6 respectively. The deleted mask is another C5 in the former (12 labeled masks), and a perfect matching in the latter (6 labeled masks). This is stricter than the [seven-edge plane comparison](https://github.com/eliottcassidy2000/math/commit/f631a1c1d807197d717cc5314ffdf3d0aea282a5); it does not address the chromatic number of the full plane.

The degree-two Moore bound at diameter d is 2d+1 and is attained by C_(2d+1); its spanning tree leaves just one cycle relation. K5 and K3,3 instead have cycle ranks six and four. The undirected support of a finite functional graph under a Collatz-type map is a pseudoforest: an underlying component is a tree or contains at most one cycle. No assertion about the actual orbit of every integer follows. The Pythagorean ternary growth tree is a different operation: nonroot vertices have three children and one parent (degree four, not two). Branching, closure around a cycle, and preserving an orientation through a seam are separate operations.
