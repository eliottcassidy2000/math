# Partial pinch cores have a quantitative private boundary: two-radius return flux

2026-12-22. After the [fully pinched cubic component exclusion](https://github.com/eliottcassidy2000/math/commit/6e2504608dee27937529fa3909d94b2eee458e50), consider the actual partial triangular pinch graph H (simple triangle-free, degrees 0..3) of the reduced degree-nine K4-free minimum-counterexample geometry. This is a necessary bound, not a selector for the full degree-nine problem.

Let N be its module count, P=Σ_v(3−deg_H v) private corners, D the degree-at-most-two vertices, Q the vertices on squares. Attach one separate leaf at each private corner; the physical sites are the augmented edges, m=(3N+P)/2. For a vertex set Z write b_r(Z) for the number of physical sites either private or incident in H to a vertex at distance <=r from Z. Put Z=D∪Q.

**Two-radius theorem:** m <= b_9(Z)+8b_1(Z). In particular, in a square-free component, m<=2103P, N<=1402P. In arbitrary components the local ten-type square closure gives m<=b_19(D)+8b_11(D), hence N<=1,441,786 P. These constants are deliberately loose; the two-radius inequality uses actual named sites and is the useful conclusion.

## 1. Return flux across a partial boundary

Let G be all augmented edge-sites not counted by b_1(Z), g=|G|, b=m−g. A good edge has both endpoints at distance at least two from D and Q. All four of its high neighbors are pinched; all modules reached in either one-edge direction are full, so the opposite continuation is pinched too. Each good site therefore has four actual directed returns i,v,f,x (opposite at v, actual at f). Its four known closing arms are distinct (a duplicate requires a square through the site). Its only other neighbor is the unique extra center. This is the local collar in [the high-girth partial-core proof](https://github.com/eliottcassidy2000/math/commit/ff213e726d820965983acb34c42677aded8ee4dc), and does not require every vertex of H to be full.

Even in the partial regime the map from admitted ordered initial high adjacencies (i,v) to final ordered high adjacencies (f,x) is injective: undo the actual matching at f, then the opposite involution at v. A terminal has at most four high adjacent edge-sites in the augmented graph (two if private). Thus at most 4b directed returns from G end outside G. At least 4g−4b have both endpoints good.

For pairs of good terminal sites use the square-free slot argument locally: each pair is high, known low, or reciprocal unique extra center; high return would give a square through a terminal, impossible. The low pair carries at most one return because any other endpoint configuration with its named closing connector creates a triangle or square through a terminal. The four known low neighbors per good site give at most 2g internal known-low pairs. Even if a low partner is not good it is not counted internally. Center pairs are reciprocal and form a matching on good sites. Each has at most four returns, one per pair of terminal endpoints (repeat middle path produces a square through the root, and a reverse return would swap the actual and opposite operations on the same connector).

## 2. A saturated internal pair is shallow

Let t count good sites incident to a module of distance <=9 from Z. Every fully occupied four-slot center pair of good sites has BOTH endpoints among these t sites. For if one terminal lies farther than nine from Z, its radius-nine neighborhood consists of full modules and contains no square vertex. The [local Petersen completion proof](https://github.com/eliottcassidy2000/math/commit/1d52f3890fab45a50e70d191089f1e0a2e37a5c5) takes place entirely in this neighborhood: the four middle paths give the subdivided K4, reverse routes force the two diagonal attachments R,S, the radius-five edge-pentagon test excludes an open last R-port. All cited local matching steps are valid because the modules queried are full. The resulting connected cubic ten-site Petersen patch would have no remaining ports, hence be a whole fully pinched component, already excluded by the [exact Petersen stitching proof](https://github.com/eliottcassidy2000/math/commit/46e279dc4bc171fc09e5667c96bc7b3c668f8415). Use this exclusion rather than a global saturation parity, since the present graph is not assumed wholly full.

Consequently at most t/2 internal center pairs can carry four returns; every other internal center pair carries at most three. With at most g/2 pairs in total,
```
4g−4b <= 2g + 3g/2 + t/2,
g−t <= 8b.
```
But g−t is exactly m−b_9(Z). This proves the two-radius theorem. The factor eight arises from one missing slot per nonsaturated center pair, paid by the actual crossing directed-return flux; it does not charge every possible far-away vertex to a single local collar.

## 3. Count the boundary or retain it exactly

For any Z in H, b_r(Z) <= (2^(r+1)−1)Σ_{v∈Z}deg(v)+P by exploring nonbacktracking outward edges and overcounting repeats. For Z=D, Σdeg(v)<=2P. Thus when Q is empty b_9<=2047P, b_1<=7P and m<=2103P. The sharper exact inequality should be used if the physical core is known.

For the arbitrary-square case, localize the independently replayed ten-type closure. If a start square has all its vertices farther than eight from D, grow its square cluster by adjoining squares sharing an edge. Until a forbidden four-square ladder is encountered, every intermediate union is one of the ten closed types, hence has at most eight vertices. The first rejected extension can add at most two vertices. Every vertex of this at-most-ten-site union is within distance six of the original square, since the four original sites are present and each new site joins by an added square. All these modules and their two-neighborhood are full. Therefore the [unconditional four-ladder veto](https://github.com/eliottcassidy2000/math/commit/d054f781ffa95311c4c97e2b43e5533789f1bf29) applies locally to any rejected extension. Otherwise the entire square cluster is one of the ten actual shapes and lies within distance four of the initial square. Its one-neighbor induced collar and all explicitly marked internal matching sites lie within the all-full region. The [combined collar audit](https://github.com/eliottcassidy2000/math/commit/6e2504608dee27937529fa3909d94b2eee458e50), including the [singleton literal-stub correction](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a), uses only those marked sites and remains valid with arbitrary far endpoint identifications. For closed cubic shapes no further edge can leave the shape. Thus a square farther than eight from D is impossible, and every Q vertex lies at distance <=10 from D (diameter two within its square).

Hence b_1(D∪Q)<=b_11(D) and b_9(D∪Q)<=b_19(D); m<=b_19(D)+8b_11(D). The tree bound gives b_19<=2,097,151P, b_11<=8191P, m<=2,162,679P, and N=(2m−P)/3<=1,441,786P. This is not claimed sharp. The geometric point is that even at girth 4 or 5 the private boundary cannot have vanishing density in increasingly large partial components.

Archive mechanisms: [Moore57 kept routes and named boundary flux](https://github.com/eliottcassidy2000/math/commit/bad9fd2ce96225f5852b8ce486ecb89923a6284d) motivates counting only directed returns crossing the actual physical boundary; [October Collatz annular Gram/overlap payment](https://github.com/eliottcassidy2000/math/commit/793ee363b488c7f88527680966f88f49578ba2a1) motivates separate inner and outer shells instead of conflating radius-one leakage with radius-nine saturation; [diameter-two Moore closed-ball cycle count](https://github.com/eliottcassidy2000/math/commit/bbe77d8f972fd6d8ec35c7c435b1c451f23fed6c) supplies the cycle-versus-ball counting viewpoint. These are analogies in method, not deductions of #151 from those other problems.

## Improvement: the open-Petersen veto shrinks radius nine to radius two

[Gauss's open Petersen-minus-edge test](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae) excludes the local ten-site patch even with both final ports open. The geometric construction of its four middle paths and two diagonal attachments is within distance two of the initial endpoint pair; the patch tests only marked internal sites, and no unknown far endpoint is read. Consequently an internal center pair carrying four returns cannot have a terminal whose both endpoint modules have distance >=3 from Z=D∪Q. In §2 use t=number of good sites incident to a vertex at distance <=2 instead, with the same flux proof. This gives the substantially stronger
```
m <= b_2(Z)+8b_1(Z).
```
When H is square-free this is m<=15P+8·7P=71P, so N=(2m−P)/3<=47P, improving the earlier radius-nine estimate and the more conservative count using only deep starting edges. In arbitrary H the local square closure from §3 gives Q⊆B_10(D), hence
```
m <= b_12(D)+8b_11(D) <= (16383+8·8191)P =81911P,
N <= 54607P.
```
Integer rounding in the last estimate can be kept as 3N<=163821P. The direct flux bound differs from counting only starts guaranteed to stay in a selected good region: the inverse of the ordered high-adjacency map limits actual boundary escapes by the number of possible terminal incidences, regardless of the start's distance. The proof depends on the open-Petersen collar audit and the physical pinch lemmas, not a general statement about arbitrary subcubic graphs.
