# How far the projective construction reaches

**PROVED.** For each prime power $q$, the points and lines of $\mathrm{PG}(3,q)$ carry a partial Moore graph for $d=q^2+q+1$ on precisely $d^2+1$ vertices. Every vertex is reached from one root by a unique path of length at most two. All point vertices and $q^2+1$ line vertices already have degree $d$. This particular partial graph at $q=2$ extends uniquely on its labeled vertices to Hoffman–Singleton. At $q=7$, **FINITE-EXACT**, none of the 2,352 affine children admits even one compatible closed star, with arbitrary spreads allowed. An exhaustive boundary calculation gives zero solutions and a symmetric fourfold cover satisfies the corresponding linear relaxation. [Unrestricted exclusion and replay](ARBITRARY-SPREAD.md) · [Each child can reach degree 50 and has degree at most 52](PACKING.md)

The construction chooses a maximum independent set whose associated design is projective space. A general degree-57 Moore graph need not have a 400-point independent set or this design. Even with the projective design, the initial line stars below are a further choice. The underlying pointed-spread completion criterion is inherited. [Prior pointed-spread construction and criterion](../moore57_nonlinear_tournament_pencils_20261124/pointed-spreads.md)

## A complete neighborhood on the full vertex set

Use $K=\mathbb F_{q^2}$. A point is a one-dimensional $\mathbb F_q$-subspace of $K^2$ and a line is a two-dimensional subspace. Write $L$ for $x=0$. Each line skew to $L$ is the graph $M_{a,b}$ of $y=ax+bx^q$ for a unique $(a,b)\in K^2$. Indeed these linear maps are distinct by the polynomial root bound, and there are $q^4$ linear maps. Two such graphs are skew precisely when
$$
N(a-a')\ne N(b-b'),\qquad N(z)=z^{q+1}.
$$
This follows by solving the difference equation for a nonzero $x$, since $x^{q-1}$ ranges over the norm-one group and $N(-1)=1$.

A spread partitions the projective points into $q^2+1$ mutually skew lines. Let $B_a=M_{a,0}$. Prescribe the following closed stars of line vertices:
$$
 S_L=\{L\}\cup\{B_a:a\in K\},\qquad
 S_{B_a}=\{L\}\cup\{M_{a,b}:b\in K\}.
$$
These are spreads by the norm criterion and point counting. They are regular (Desarguesian), obtained from field multiplication, conjugation and linear changes of coordinates.

Keep every point–line incidence edge. Add the line edges from $L$ to the $B_a$ and from each $B_a$ to its $q^2-1$ children $M_{a,b}$ with $b\ne0$. These $q^4$ edges form a tree on the $q^4+1$ line vertices involved. There are no triangles or quadrangles. Two points determine a unique line. The ends of a line edge are skew, and the line neighbors at any vertex are mutually skew. These observations exclude all the short cycles using both incidence and line edges. The tree excludes the ones supported only on line edges.

There are $(q+1)(q^2+1)$ points, each of degree $d$, and $(q^2+1)d$ lines, each incident to $q+1$ points. Their total is $d^2+1$. The $q^2+1$ prescribed line stars are saturated. In particular, $L$ and each of its $d$ neighbors have degree $d$. The absence of short cycles gives $1+d+d(d-1)=d^2+1$ distinct vertices within two steps of $L$.

At $q=7$ this gives **400 points, 2,850 lines, 25,201 edges and 450 saturated vertices**. A full graph would have 92,625 edges. The same construction works at $q=3,4,5,8$, although degrees $13,21,31,73$ are excluded globally. This supplies explicit examples of why complete coverage from a distinguished root can coexist with impossibility at other roots.

## What the next star must contain

Fix the child $C=M_{0,1}$ of $B_0$. Every other child reduces to this case under $(x,y)\mapsto(x,ax+by)$ with $b\ne0$, which preserves the prescribed family of stars. Its possible closed star $S$ must be a spread through $B_0,C$. In a complete graph it meets the closed star of an adjacent line in its two endpoints. Two skew nonadjacent lines have one common line neighbor, while intersecting lines already have their unique common point. Hence $S$ contains no other $B_a$ and omits $L$. Write $F_a=\{M_{a,b}:b\in K\}$. The required bin sizes are
$$
 |S\cap F_0|=2,\qquad
 |S\cap F_a|=\begin{cases}0&N(a)=1,\\1&a\ne0,\ N(a)\ne1.\end{cases}
$$
Indeed $C$ meets $B_a$ precisely for $N(a)=1$. The remaining $q+1$ lines of $S$ meet $L$, one at each of its points. Conversely, any spread through these axes which excludes the other centers and has these bin sizes satisfies every compatibility test against the prescribed line stars. This gives an exact question about a single further star. It is weaker than completing all remaining stars simultaneously.

## Regular continuations

In coordinates with $B_0,C$ as axes, a regular spread is the axes together with the graphs of the maps in $g\mathcal A^\times$, where $g\in\mathrm{GL}(2,q)$ and $\mathcal A$ is a conjugate of the multiplicative field algebra $K\subset M_2(\mathbb F_q)$. To see completeness, send the two axes of the standard field spread to the prescribed ones. Its stabilizer is transitive on ordered pairs of distinct spread lines by fractional linear transformations over $K$, so the change from one pair of axis coordinates to the other is given by two independent invertible linear maps. This gives all sets $g_1K^\times g_2^{-1}$, exactly the stated form. An $\mathbb F_q$-semilinear change introduces no new sets since field automorphisms preserve the standard family. Distinct cosets determine their algebra by taking the quotients with any one member. For $q=7$ the enumeration gives 21 algebras, each with 42 cosets.

For each candidate spread $R$ define its defect $\sum_a\bigl||R\cap F_a|-|S\cap F_a|\bigr|$. Each replacement of a line by another changes this defect by at most two. The parent column in the table also requires $R\cap S_L=\{B_0\}$ and $|R\cap F_0|=2$.

| $q$ | Degree | Regular spreads through the two axes | Pass parent conditions | Pass every prescribed star | Minimum defect over all candidates |
|---:|---:|---:|---:|---:|---:|
| 2 | 7 | 2 | 1 | 1 | 0 |
| 3 | 13 | 18 | 1 | 1 | 0 |
| 5 | 31 | 200 | 31 | 0 | 12 |
| 7 | 57 | 882 | 113 | 0 | 32 |

**FINITE-EXACT.** At $q=2$ there are 56 spreads in total on the 15 projective points, obtained by ordinary exact cover. The five given stars force one choice for each of the 35 lines. The resulting graph meets the common-neighbor conditions on all 1,225 unordered vertex pairs. At $q=3$ the [unrestricted uniqueness proof](MOMENTS.md) forces the same regular star at each of 72 children, and every ordered choice respects reciprocity. Among their unordered pairs, 1,296 violate the prescribed intersection cardinality. Thus a single consistent continuation and even pairwise reciprocity can conceal the obstruction. At $q=7$ a spread through the two axes must replace at least 16 lines of any regular spread through them to meet the bin requirements. [Exact regular-spread and small-order replay](projective.py)

## How much local symmetry can survive

The prescribed stars and the marked pair have a dihedral symmetry $D$ of order 16 at $q=7$. For a generator $h$ of $K^\times/\mathbb F_7^\times$, the map $g:(x,y)\mapsto(hx,h^7 y)$ has projective order eight. The map $s:(x,y)\mapsto(x^7,y^7)$ fixes the pair and conjugates $g$ to its inverse projectively. This group is available before choosing the next star.

Each continuation must cover the 384 projective points outside $B_0,C$ and the 40 prescribed nonzero affine bins exactly once. The candidate lines exclude other $B_a$ and meet neither axis. There are 1,664 candidates, each covering its eight points and, if affine, its one bin. To test invariance under a subgroup, collect the candidate lines into its orbits, discard any orbit covering a column twice, and perform exact cover on the remaining orbit rows. Choosing the least-populated uncovered column and branching on all remaining rows is exhaustive.

| Subgroup up to conjugacy in $D$ | Eligible orbit rows | Search nodes | Covers |
|---|---:|---:|---:|
| $\langle g^2\rangle$ | 416 | 2,083 | 0 |
| $\langle g^4,s\rangle$ | 214 | 14 | 0 |
| $\langle g^4,gs\rangle$ | 352 | 1,362 | 0 |

Every subgroup of $D$ of order at least four contains one of these up to conjugacy. Thus the orbit-cover test alone forces at least eight conjugates. The boundary-moment calculation excludes all three remaining conjugacy classes of involutions as well. Every compatible star would have **16 distinct images** under this local dihedral action. Both tests allow arbitrary spreads. [Moment identities and the trivial-stabilizer proof](MOMENTS.md) [Dependency-free orbit exact-cover replay](orbit_cover.py)

## Escaping regular spreads requires at least three regulus reversals

**FINITE-EXACT.** Start at *any* regular spread in $\mathrm{PG}(3,7)$, even one omitting both marked axes. No sequence of at most two regulus reversals produces a spread compatible with the prescribed stars at $C$. A regulus reversal replaces eight mutually skew lines on one ruling of a hyperbolic quadric with the eight lines of its opposite ruling. It preserves the covered projective points.

Assign 50 classes to eligible lines. The two marked axes have distinct private classes, 40 classes are required nonzero affine bins, and the eight remaining classes are the points on $L$ met by eligible non-affine lines. Each eligible line contributes one class and every other line contributes none. A spread is acceptable precisely when it represents all 50 classes. Its class count bounds its possible overlap with any acceptable spread. Reversing one regulus raises the class count by at most eight.

To enumerate all regular spreads without repetition, fix a projective point $p$. In a spread its carrier $B$ is one of 57 lines. For each $B$ fix a point $r$ outside it. The carrier $D$ of $r$ must be one of the 49 lines through $r$ skew to $B$. The preceding two-axis calculation lists 882 regular spreads through $B,D$, giving $57\cdot49\cdot882=2,463,426$ in total.

The largest class count is **41**, attained by exactly one regular spread. Only **858** attain at least 34 classes, the minimum needed two reversals before a solution. For each such spread, group all outside lines by the spread members they meet. The eight lines opposite a regulus have the same eight-member signature. There can be at most eight transversals of such a signature, since three skew lines determine a regulus and its opposite. Thus replacing every eight-member signature with its eight transversals tests every possible reversal. Reapply this procedure to successive spreads whenever their class count is at least 42. Among **300,300 first reversals** the maximum intermediate score is 42. Testing all **5,194** second reversals from eligible intermediate states gives zero completions. [Full enumeration and trade replay with NumPy](regular_distance.py)

## A symmetric fourfold cover exists

**PROVED by explicit certificate.** All 424 exact-cover equations for the next line have a nonnegative rational solution invariant under the entire local dihedral group. A multiset of 192 candidate lines covers each of the 384 points and each of the 40 affine bins exactly four times. It consists of ten orbits of size 16. Eight orbits occur once and two occur twice. Dividing the line multiplicities by four gives weights in $\{0,1/4,1/2\}$ with every required sum one. Adding four copies of each marked axis gives a fourfold cover of the whole projective point set.

The ten orbit representatives are given as pairs of points determining their lines, with coordinates and normalization in the executable certificate. Direct addition of all 424 integer column sums verifies the result. Thus the integral equations fail even as their rational relaxation admits a symmetric solution with denominators dividing four. [Fourfold-cover certificate](orbit_cover.py)
