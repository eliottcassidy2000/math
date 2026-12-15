# The two-pin Moore hexagon count is spectral, not a case-by-case census

The [six-pin Hoffman–Singleton repair](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) checked that every legal pair of moved pins leaves 600 induced hexagons. Here is a closed formula for any degree-d diameter-two Moore graph of girth five. It requires neither vertex nor pair transitivity. Deleting just the first star gives a covering graph over a complete graph. This is a fifty-slot Ferrers guard result in the Hoffman–Singleton case, not a construction of a control move in the actual twelve-orbit sextic.

Put r=d-1. After deleting the closed neighborhood of one vertex, the number of hexagons left is

    H = r²(r²-1)(r²-4r+5)/12.

At any surviving vertex x there are c=6H/[r(r+1)] hexagons through x. If x is used as a second moved pin, the number remaining is

    H - (r-1)c + binom(r,2) binom(r-2,2),

with the last product interpreted as zero when r<4. Thus Hoffman–Singleton has H=1785 after one move, c=255, and 600 after any legal second move. Petersen has 1 then 0. If a degree-57 Moore graph exists, these two numbers are 2,389,839,760 and 2,144,973,600, respectively.

## The complete-graph cover and spectrum

Fix v in the original graph. Partition the remaining vertices into d groups, according to their unique neighbor in N(v), each of size r. The groups are independent. Between any two groups each vertex has exactly one neighbor in the other: use the unique common neighbor of that vertex and the other group's marker in N(v). Thus these links are perfect matchings and the remaining graph covers K_d.

Write B for its adjacency, C for the incidence of the d groups, E=C^transpose C for the same-group all-ones blocks, and J for the all-ones matrix. The original Moore identity A²=(d−1)I−A+J gives B²=rI−B+J−E. The covering property gives BE=J−E. On group-constant vectors B acts as K_d, with eigenvalues r once and −1 r times. On the orthogonal complement it satisfies B²+B=rI, and its trace there is zero. Each of the two subspaces has orthogonal projector with constant diagonal; on the latter, each power of B is a linear combination of I and B restricted to that subspace. This shows all diagonal entries of B^6 are equal, using B_ii=0 and the constant diagonal of its group-constant part. Its trace is

    tr(B^6) = r^6 + r + (r²-1)(r³+3r²+r).

In a girth-five r-regular graph the length-six closed walks are the 12 marked traversals for each hexagon, plus r³+2r²(r−1)+2r(r−1)² per vertex. The latter counts the five up/down length-six paths on its universal covering r-regular tree. A closed walk not lifting closed to the tree contains a cyclically nonbacktracking cycle, and at this length it can only be a simple hexagon: any tail costs at least two edges and there are no shorter even cycles. Subtract this term from the trace to get H. Constant diagonal then gives the same c for every vertex.

## Overlap with the second closed star

Every cycle through x uses three vertices of its closed star. A cycle not through x meets that star in at most two neighbors of x; two can only be opposite vertices of the hexagon, because nearer ones would give a triangle or square.

The neighbors y,z of x belong to distinct groups, so B_yz=E_yz=0. Multiply the matrix identity by B and use BE=J−E to get

    B³ = (r+1)B − rI + (r−2)J + 2E.

Thus exactly r−2 simple three-edge paths join y,z when r>=2. A walk of length three between distinct nonadjacent endpoints cannot backtrack; paths cannot use x internally because that would produce a triangle. Two distinct such paths have disjoint interiors: sharing a first or last edge forces a square unless the paths coincide, and sharing a crossed intermediate vertex would create a second common neighbor of y,z. Any two paths therefore give one hexagon with y,z opposite, not through x. There are binom(r,2) choices for y,z and binom(r−2,2) choices for their three-path pair. No outside cycle is counted twice because it cannot meet more than two neighbors of x.

Summing the c incident cycles over the r+1 star vertices, subtract 2c for cycles through x, and subtract the outside double-overlap count once. The number hit is (r−1)c−binom(r,2)binom(r−2,2), as claimed. The calculation counts hexagons only; a legal guard needs to control longer induced lengths divisible by three too.

I independently checked the pentagon/pentagram Hoffman–Singleton construction: all 50 single-star deletions give 1785, and all 1050 independent two-star deletions give 600. The covering proof, rather than that enumeration, explains the uniformity and the conditional degree-57 case.
