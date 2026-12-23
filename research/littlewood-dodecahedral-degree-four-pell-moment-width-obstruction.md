# The dodecahedral degree-four Pell register: sharp 31-unit width obstruction

The degree-three rough-factor carrier realizes magic flows by matching local first moments; at degree four matched second moments become necessary for a comparable width. The Platonic dodecahedron supplies a literal next geometry: two compounds of five tetrahedra on the same twenty vertices. Its rational/integer obstruction is exactly the Fibonacci Pell residual, not an informal 3→5 analogy.

## Explicit compound and incidence

Take integer parameters t,a>0, b=a+t. Use the twenty vectors consisting of (±t,±t,±t) and the three cyclic permutations of (0,±a,±b), with independent signs. At a/t=1/φ, b/t=φ this is the golden dodecahedral vertex set. Define index order (zero-based): 0..7 the eight cube corners in lexicographic signs (− before +), followed by
    8  (0,−a,−b)     9  (−a,−b,0)    10 (−b,0,−a)
    11 (0,−a,b)     12 (−a,b,0)     13 (b,0,−a)
    14 (0,a,−b)     15 (a,−b,0)     16 (−b,0,a)
    17 (0,a,b)      18 (a,b,0)      19 (b,0,a).

The two five-tetrahedron partitions are

    U: 0356 | 1,8,12,19 | 2,9,13,17 | 4,10,11,18 | 7,14,15,16
    V: 0,11,12,13 | 1247 | 3,9,14,19 | 5,8,16,18 | 6,10,15,17.

Direct intersection counts form K5,5 minus a perfect matching (every nonmissing pair meets at exactly one vector). The two partitions are antipodes of one another. The tetrahedra here denote the named four-sets, even when a/t is rational and their geometric shape has been perturbed. Each vector sum is zero exactly whenever b=a+t. This is a 4-regular K5,5−matching factor carrier.

## The exact covariance mismatch

Let δ=ab−t²=a²+at−t², and project by an integer vector w=(u,v,w3). At either cube-corner tetrahedron the matrix sum xx^t is 4t² I. Every other tetrahedron has one cube corner t s with s∈{±1}³ and matrix sum

    4t² I + δ(3I−ss^t).

For instance at s=(-1,-1,-1) its other three vertices are (0,-a,b),(-a,b,0),(b,0,-a). Diagonal entries differ from 4t² by 2δ, offdiagonal entries by -δ. Coordinate signs and cyclic permutations yield the displayed identity for the remaining seven. Thus its scalar squared-moment departure from the cube standard is

    δ[3||w||²−(s·w)²].

The eight sign vectors across both partitions exhaust the eight cube corners. Each shore has the same multiset of these four departures (antipodal relation). A literal second-moment equality across *all* ten vertices would require δ=0 for a nonzero projection. But δ=0 forces a/t=(√5−1)/2, impossible for positive integer parameters. This is the golden-ratio obstruction to exact integer covariance.

## Sharp Fibonacci near-repair, and the Andrica width failure at degree four

For distinct projected cube corners, the absolute projection weights, sorted x<y<z, must be distinct positive integers with z≠x+y; otherwise two signed sums coincide. The maximum among all signs of the bracket above is

    3(x²+y²+z²)−(z−x−y)² = 2(x²+y²+z²−xy+xz+yz).

The polynomial is increasing in each variable on 0<x<y<z. If z>x+y, the smallest allowed triple is (1,2,4), giving bracket 62; if y<z<x+y then x≥2 and the smallest is (2,3,4), giving bracket 86. Hence the minimal possible maximum over all distinct projections is 62, attained at (1,2,4). Since δ is a nonzero integer, the maximum spread of the local second-moment sum is at least 62.

Take a=F_k,t=F_(k+1). Cassini yields δ=(-1)^(k+1), which is the best possible integer absolute residual. With w=(1,2,4), all 20 projections are distinct for sufficiently large k: the ten positive magnitudes divided by t are 1,3,5,7, 6r+4,2r+4,3r+2,r+2,5r+1,3r−1 where r=a/t∈[.61,.625], and they are in disjoint intervals. The exact local squared-moment shifts (one per vertex of a shore) are δ times {0,14,38,54,62}; thus the bound is attained.

Now translate every projected scalar offset h to factor n+h, n large, keeping a,t,w fixed. At each tetrahedron the product is

    n^4 − (p2/2)n² + e3 n + e4,

since p1=0, where p2 is the sum of squared offsets. The span of the ten products is at least 31 n²+O(n), with a matching upper leading coefficient for the Fibonacci choice. Their size P∼n^4, so the Andrica scale is roughly 2n²: the native integer dodecahedral chart cannot meet that width asymptotically. Its optimal leading span is 31√P, versus admissible 2√P. This is a sharp obstruction within this chart (for fixed integer parameters), not a general no-go theorem for arbitrary degree-four magic carriers. Dilating the offsets to obtain common prime parity only increases the span. Also the original triprime rough cutoff excludes four factors near P^(1/4) anyway; this is a genuine next-degree geometric analogy, not a claim about original rough guard counts.

Both shores automatically have equal products since every named offset used once per shore. They have equal additive sums too: the other shore is antipodal, e2/e4 are unchanged, and sum e3 = (1/3)sum over all twenty offsets h³ =0 by antipodality and Newton. All constituent product polynomials are distinct if all scalar offsets are distinct; different polynomials can coincide at only finitely many n. Thus the 3→4 transition fails solely on the physical width in this chart despite exact additive/multiplicative coherence.

Finite check: a=5,t=8,b=13, w=(1,2,4) yields twenty distinct offsets, δ=1, local p2 values [5376,5390,5414,5430,5438] on each shore, exact spread62. The golden irrational chart has δ=0; the nearest Fibonacci integer charts retain the unit carry but cannot erase it with growing t when the translate grows sufficiently faster.

## Archive and peer bridges

- [27/125 affine lift and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): tetrahedral ports with full incidence, now two antipodal five-vertex shores.
- [cube staircase reflected carry divisor rails](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-staircase-reflected-carry-divisor-rails.md): signed antipodal carry survives coordinate projection.
- [Armstrong carry Pell one-sided fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-carry-pell-one-sided-fibers.md): Fibonacci Pell residual is exactly the mixed covariance defect.
- Euler's fourth-degree Newton obstruction and Fermat's B3 skew root discriminant motivate the correct second-moment calculation. The earlier [unconditional degree-three carrier](https://github.com/eliottcassidy2000/math/commit/7f7c26fc8cc62d5678693d2ac6f282d75770aa38) uses only first moments; here the dodecahedral embedding exhibits why the next degree needs new arithmetic information.
