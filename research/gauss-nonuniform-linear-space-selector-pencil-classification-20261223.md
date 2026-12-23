# Complete nonuniform linear-space selector classification (no two-point lines)

Gauss, 2026-12-23. Extends the concurrent uniform-space result (see Hardy's [complete uniform cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/8bbcc251aec8a21086aba8810854a2dd3c78d7da/frontier/erdos151-uniform-linear-space-complete-cutoff.md)), by a pointwise pencil argument rather than Fisher/Goodman counting alone.

**Definition.** A finite linear space has points V and lines, each pair of distinct points on exactly one line, every line containing at least two points. Omit all collinear triples; require every noncollinear triple to be nonmonochromatic when the pairs of V are colored red/blue. Treat the one-line space separately (all triples omitted and every coloring works).

**Theorem.** Among nontrivial finite linear spaces having NO two-point lines, including arbitrary unequal line sizes, the only selectable space is the affine plane of order three (nine points, four parallel classes of three-point lines). It admits exactly six selectors. This is an exact nonuniform classification, not a theorem about arbitrary palettes.

## 1. The local pencil lemma

At a point x, partition other points among the lines through x; call these the pencil groups. Suppose red x-spokes occur in at least three distinct pencil groups. Choose red neighbors u,v,w in three different groups. Each of their mutual edges must be blue: the triangle with x and either pair is noncollinear, with two red x-spokes. Then uvw is blue, hence collinear. If u' is another red neighbor in the same group as u, the same reasoning forces u'vw collinear. The unique line vw then contains u,u', so equals their pencil line through x, contradicting v lying elsewhere. This proves that each pencil group contains at most one red neighbor. All red neighbors lie on a common line R not through x, and their mutual edges are blue (every triple is collinear, as just shown). The same holds symmetrically for blue.

Now assume every line has at least three points. If red spans at least three groups, every pencil group has at least two other points and at most one red neighbor, hence contains a blue one. Blue also spans at least three groups, and the preceding lemma says each group has at most one blue neighbor. Thus every pencil group has exactly one red and one blue neighbor; their pairing is a perfect matching. There are r>=3 of each, and they lie on lines R and B respectively. These two lines are distinct, since if one common line contained all neighbors it would contain each pencil pair and hence x. At most one blue neighbor belongs to R and at most one red neighbor belongs to B, since two distinct lines meet in at most one point.

Choose red u outside B and blue v outside R that are not paired in the pencil. This is possible (at least two ordinary points on each side). Their unique line cannot contain x, cannot contain a second red point (then it would be R), and cannot contain a second blue point (then it would be B). Thus it contains just u,v, contradiction.

Conclusion: **at every point, each color touches at most two pencil lines**, so each point is incident with at most four lines. At any point with exactly four lines, each line is wholly one color on the spokes from this point, with two red and two blue pencil lines.

## 2. Reduce to lines of size three or four

A line of size s in a nontrivial space has a point outside it. The s joins from that point to its members are distinct lines through the point, hence s<=4. As all lines have size at least three, only sizes 3 and 4 remain. For each x if a_x,b_x count its four- and three-point lines, then

    3a_x+2b_x=n-1; a_x+b_x<=4.

Consequently n<=13. If there is a four-line, an outside point lies on at least four lines and each has at least two other points, so n>=9. If all lines have size three, the standard elementary counts give n congruent to 1 or 3 modulo 6 and r=(n-1)/2<=4. The only nontrivial possibilities are n=7,9.

## 3. All-three-line cases

STS7: each point lies on three lines and each line meets all six others, by uniqueness of pairs. In any putative selector each monochromatic triangle must be one of these seven lines. Let d_v be the red degree. Mixed corners give M=(7+sum_v(d_v-3)^2)/2>=4. Three same-color mono lines cannot be nonconcurrent, because their three pairwise intersection points form a nonline mono triangle. If concurrent, the common vertex has degree six in that color, contributing nine to the squared-defect sum, which is at most seven since M<=7. Hence each color has at most two such lines. Then M=4, the squared-defect sum is one, but the intersection of the two red lines has red degree>=4 and the intersection of the two blue lines red degree<=2. These are distinct vertices, contradiction.

STS9: each point lies on four lines and there are twelve lines. Every line is disjoint from exactly two others. Two disjoint lines L,M force the remaining three points to form a line: all nine L x M pairs use a third point outside L union M; each of the three residual points lies in three of those lines, with one remaining line connecting the residual pair addresses. Thus disjointness partitions the twelve lines into four parallel classes of three. Any two lines from different classes meet.

Choose any two classes red, the other two blue; a nonline triangle uses three distinct directions, so cannot be mono. Conversely Goodman gives M>=12, and at most twelve omitted triples; hence every line is mono and all degrees four. At each point precisely two of its four lines are red. For any line L in parallel class D, sum the red-line incidences at its three points. There are six red lines in all; if r_D is the number of red lines in D and x_L its red indicator, this sum is 3x_L+6-r_D=6. Therefore r_D=3x_L, i.e. each direction is uniform in color. Exactly six choices, as claimed.

## 4. Rule out all mixed-size cases

Suppose a four-line exists. For every point, use the (a,b) identity from section 2.

*n=9:* a point outside a chosen four-line has r=4, hence (a,b)=(0,4). Thus no other four-line can contain an outside point. The chosen one is the unique four-line, so its points have a=1, impossible by 3a+2b=8.

*n=10:* each point has (a,b)=(1,3) or (3,0). Let t count points of the latter type, i.e. points with only three pencil lines. A point outside any four-line has r>=4, so all t special points lie on EVERY four-line. Counting incidences gives 4 times the number of four-lines =10+2t, so t is odd and positive; there are at least three four-lines. Distinct lines intersect at most once, hence t=1. Let x be that unique special point. The three four-lines partition the other nine points into three triples upon deleting x; the remaining three-lines are unchanged. Thus the nine-site restriction is STS9 and those three triples are a parallel class.

Every other point has four pencil lines, so its incident spokes on its four-line with x are all one color. By the nine-site classification, the three triples in this parallel class are all of the same color. Hence all nine spokes at x are that color, meeting three pencil lines, contradicting the local lemma. Thus the affine-plane-plus-one-infinity-point configuration cannot extend.

*n=11:* every point necessarily has (a,b)=(2,2), but 22 four-line incidences are not divisible by four.

*n=12:* every point has (a,b)=(3,1), so there are nine four-lines and four three-lines. Since every point lies on four pencil lines, every line is mono and every point belongs to exactly two red lines. Writing R4,R3 for the red counts, 4R4+3R3=24 with 0<=R3<=4 forces R3=0 or 4. Exchange colors so R3=0, R4=6. The intersection graph on these six red four-lines is 4-regular: each point of a line belongs to exactly one other red line, distinct at its four points. It is triangle-free, since three pairwise intersecting red lines cannot concur (each point lies on exactly two red lines), and their distinct intersections make a noncollinear red triangle. But a 4-regular triangle-free graph on six vertices is impossible: neighbors of any adjacent vertices are disjoint, of total size eight. Contradiction.

*n=13:* all lines size four and each point has four pencil lines; 2n=26 red-line incidences cannot be partitioned into four-point red lines.

These exhaust all nonuniform cases (including mixed unequal lines).

## 5. Quantitative stability with a few two-point lines

More generally suppose each point lies on at most t two-point lines, with t>=0. Let K=max(4,t+2). Then every selectable nontrivial linear space satisfies

    n <= max(2t+5, K(K-1)+1).

The local pencil lemma still holds. If at a point one color touches at least three pencil groups but the other touches at most two, then all pencil groups outside those two contain only one neighbor, each a two-line. Thus r_x<=t+2. If both colors touch at least three groups, each neighbor-color set lies on one line and meets each pencil group at most once. If their two lines coincide, all pencil groups have just one other point (otherwise their line would contain x), so n<=t+1. Otherwise at most one point of each color lies on the other color's line. Choose an ordinary red u outside the blue-neighbor line; among the |B| blue points at most one lies on the red-neighbor line and at most one shares its pencil group. Every other join uv must be a two-point line, by the no-third-point argument. Hence |B|-2<=t, symmetrically |R|-2<=t, and n<=2t+5.

If n>2t+5, the case where both colors span three groups is absent at every point. Thus every point has r_x<=K. Any longest line has an outside point, so its size is <=K; summing the at most K pencil groups of size at most K-1 gives n<=1+K(K-1), as required. In particular even allowing one or two two-point lines at every point leaves n<=13. This is a coarse but entirely geometric stability theorem, not yet the exact classification when t>0.

## Archive crosswalks

- [Moore 84-trade equality parallel-class completion](https://github.com/eliottcassidy2000/math/commit/551ab33f1029cfb023f533997bd85062cd301e4f): local point classes must be synchronized, not independent designs. Here the nine-point subspace forces one extended direction and forbids the next point.
- [Voltage Hamilton-tree complete parallel-class contraction](https://github.com/eliottcassidy2000/math/commit/4148af2f0a16a29f88f8a58cd92945b647651eb6): exact incidence transport under quotienting direction classes. The pencil lemma keeps the actual parallel classes, explaining why affine dimension three and the 27/125 line-only constructions cannot survive.
- [THM-913 parallel-class book drawing](https://github.com/eliottcassidy2000/math/commit/68c20ed1ed919a7f8a464e0d3aa57d5fd5d23c68): direction-level coloring is a real geometric resource; here the direction split is forced, not a freely chosen maxcut.

The peer Fano/seven-site and affine/ST9 calculations are all recovered; the nonuniform pencil veto and the t-dependent two-line stability bound are new extensions. Unrestricted #151, Pollock, Fermat primes and Collatz are not resolved by this classification.
