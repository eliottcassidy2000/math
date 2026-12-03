# An integer's common geometry: joins, product grids, pointed lattice meshes

Extend the repo's summand vs multiplicand antidiagonals and
hyperbolas:
../../../07-reflections/the-geometry-of-the-summand-and-multiplicand-graphs-and-why-the-AP-is-the-LRC-wall-s560o.md

[Ferrers diagrams of every integer](FERRERS.md) sort these blocks into rows of a common area. They recover factor grids as rectangles, make the minimum term count visible as height, and give a mixed-radix obstruction to every fixed linear bound across simplex dimensions. [Drawn examples at 24](24.svg) · [Arbitrary-target diagram generator](atlas.py) · [Sharp budget proofs](BUDGETS.md)

## A common object for each N, with two different operations

Use the N marks of a strip, or equivalently the N vertices of the
standard simplex Delta^(N-1). An ordered decomposition N=a_1+...+a_k
cuts the strip into blocks; on the simplex the block faces have join
the entire simplex. Changes of order are permutations of the marks.
A decomposition N=ab identifies the same marks with the a-by-b
vertex grid of Delta^(a-1) times Delta^(b-1). On probability coordinates
this product geometry sits in the common simplex by (u,v)->u tensor v
(the rank-one probability arrays); its convex hull is the full
simplex, not the tensor-product locus itself. Splitting rows or columns
gives literal distributivity a(b+c)=ab+ac on the same marks.
This is the strip-and-grid model of x+y=N and xy=N, not an assertion
that addition and multiplication are the same operation.

Give a block an internal label by bijecting its marks to the selected
shape's discrete points. The cut positions are a directed path from
0 to N in a DAG whose allowed steps are the part sizes. Minimum term
count is shortest path; no membership conclusion is inferred merely
from the existence of the ambient strip. Greedy certificates suffice
for ordinary existence when the family contains 1; optional dynamic
programming finds the minimum. Prime blocks are precisely those
with no nontrivial Cartesian factor grid. Zeckendorf's blocks are
selected by an independent set of positions in the Fibonacci index path
(no adjacent indices; use 1,2,3,5,...), read by its canonical greedy rule.

For primes: N=1 is exceptional. Every odd N>5 has a three-prime
decomposition (Helfgott, https://arxiv.org/abs/1501.05438). Every even
N>=10 has an unconditional four-prime fallback, writing N=3+(N-3).
The small N are direct. Every even N>2 having a TWO-prime decomposition
is binary Goldbach and remains open. The algorithm first checks one
or two primes, then uses the relevant proved fallback.

## One lattice recipe for all the polygonal, polyhedral and simplex blocks

Triangulate the outline by pulling from a vertex, without adding any
vertices. On each simplex count rational-barycentric points with
nonnegative integer barycentric coordinates of total n-1, dividing by
n-1 to view the points geometrically for n>=2. Count on relative
interiors so common faces glue just once. If f_i counts i-faces of
the triangulation, the total is sum_i f_i*binom(n-2,i) for n>=2:
inside an i-face use i+1 positive coordinates. At n=1 the convention
is one point. This is a triangulated barycentric mesh, not a claim
about a shared ambient Euclidean lattice for all solids.

For a polygon with r sides the fan gives i+ (r-2)*binom(i,2) at
index i. For a d-simplex it gives binom(i+d-1,d). For a regular
3-polytope of V vertices, F faces each an r-gon, and valency delta
at a vertex, take a cone from that vertex over triangulations of
the F-delta nonincident faces. There are t=(F-delta)*(r-2)
tetrahedra. For this mesh the triangulated boundary has 2V-4 faces,
and interior triangles are shared twice. Thus f_2=2t+V-2 and Euler
gives f_1=t+2V-3. The polynomial on the shared binomial basis is

    n + (V-2)*binom(n,2) + t*binom(n,3).

The five (V-2,t) pairs are (2,1),(6,6),(4,4),(18,27),(10,15)
for tetrahedron, cube, octahedron, dodecahedron, icosahedron.
They recover the five usual sequences. Cube–octahedron duality
keeps the physical edge count 12 but exchanges the face and vertex
counts, changing both coefficients. This explains what is preserved
and what is changed without equating their very different additive
budgets.

Every r-gonal family has the Fermat–Cauchy budget r
(https://isa-afp.org/entries/Polygonal_Number_Theorem.html).
Every fixed d-simplex family has some uniform bound, by the
Waring–Kamke theorem for integer-valued polynomials: its polynomials
are nonnegative on nonnegative indices and include both 0 and 1.
Kamke produces a bound for all sufficiently large targets and
the finite prefix can be covered with 1's. See
https://doi.org/10.1112/S002461070000884X .
This gives a finite bound, not d+2. The cube budget 9 is classical;
the corrected sharp budgets are 15 and 22 for icosahedral and
dodecahedral numbers (https://arxiv.org/html/2608.08019v1).
Tetrahedral five and octahedral seven remain open; do not mistake
existence with arbitrary many terms for existence within those budgets.

## Exact simplex budget counterexamples

At d=4, N=64 uses only available denominations 1,5,15,35.
A minimum uses exactly four 1s (congruence modulo 5 and replacement
of five ones by one 5). In units of five the remainder is 12,
which requires four terms from {1,3,7}. Thus eight terms are
necessary, not d+2=6.

In every dimension d the first three denominations are 1,d+1,
(d+1)(d+2)/2. For N=(floor(d/2)+1)(d+1)-1, only the first two
are usable. The minimum is d+floor(d/2). For d=57 this is
N=1681=41^2, with 28 copies of 58 and 57 ones, exactly 85 terms.

The gap can be stronger: 513270 needs exactly 118 terms at d=57.
The available denominations are 1,58,1711,34220 (next is 521855).
Since all except 1 are divisible by 29 and 58 ones can be compressed,
the count x of ones is 28 or 57. Normalize the remainder by 29,
so available denominations become 2,59,1180. Write the total
weight in 59-units as m, obtained with floor(m/20) terms of 1180
and m mod 20 terms of 59. For the fixed remainder Q, permissible m
have Q-59m even and nonnegative; increasing m by two saves 59
terms of size 2 and adds at most two terms of larger size. Thus
maximize m in the permitted parity. For x=28, (Q,m)=(17698,298),
giving 58 terms of size 2, 18 of 59 and 14 of 1180, plus the ones.
For x=57, (Q,m)=(17697,299), giving 28,19,14 plus the ones.
Both use exactly 118. No claim it is the final hard target.

## One fully worked input

At 1681, the grid is 41 by 41, Zeckendorf is 1597+55+21+8,
and the prime decomposition is 3+11+1667. The same strip is one
square, or 1653+28 (triangular), or 1080+425+176 (pentagonal).
For the five solids:
 tetrahedron 1540+120+20+1;
 cube 1331+216+125+8+1;
 octahedron 1156+231+231+44+19;
 icosahedron 1128+456+48+48+1;
 dodecahedron 816+455+220+84+84+20+1+1.
All can be relabelled on the same 1681 vertices as described above.

Generate decompositions for arbitrary positive integer input, lists
of polygon sides and simplex dimensions:
  node deck.js 1681 3,4,5,6,7 4,57 --optimal
Omit --optimal for the constructive greedy figurate route (no
uniform budget claimed for greedy). The program uses arbitrary
integer arithmetic but exact primality/partition search is intended
as a reference, not as a fast large-input algorithm.
  node deck.js --check
