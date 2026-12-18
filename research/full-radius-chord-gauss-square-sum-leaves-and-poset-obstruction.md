# The full radius chord: exact Gauss count, forced leaves, and a poset obstruction

Take the two radius endpoints (R,0),(0,R), so d=√2 R. In the rectangle construction the inner hypotenuse also has length R; it is parallel to d only when its legs are equal. For positive integer R, use the **strict** full-chord cap x+y>R in the 1/8 wedge 0<x<y, x²+y²≤R². This is the half of the quarter-circle cap cut by d, not the cap cut by the separate axis-to-diagonal staircase chord. The shear (x,y)↦(x+y,y−x) makes the full chord a straight cutoff, with the two shear coordinates having the same parity.

## Gauss identity

Let C(R) count cap cells and D(R) count grid points in the full closed disk. The strict wedge on or under the chord contains floor((R−1)²/4) positive lattice points: count (x,y) with x<y and x+y≤R. The disk count is exactly

    D(R) = 8 C(R) + 8 floor((R−1)^2/4) + 4R + 4 floor(R/√2) + 1.

The last three terms restore axes, diagonals and center. Equivalently, subtract the exact lattice baseline and the disk discrepancy is eight times the cap discrepancy. This is an equality of counts, not an equivalence of named adjacencies.

## A growing band of compulsory square-sum leaves

Form the graph on {1,...,R−1} with an edge x<y if (x,y) is in this cap and s=x+y is a square. On each square slice the low endpoint is in the integer interval

    ceil(f_R(s)) ≤ x < s/2,     f_R(s) = (s−sqrt(2R²−s²))/2.

The reflection y=s−x gives its unique partner on that slice. The lower front satisfies f_R'(s)≥1 for s≥R. Let k=floor(sqrt(R))+1, s=k² and t=(k+1)². For R≥144 the entire interval [ceil f_R(s),ceil f_R(t)−1] is below s/2, so every vertex there is a leaf of the full cap graph. Indeed t≤R+4√R+4≤49R/36 and t−s≤2√R+3≤3R/16. Hence sqrt(2R²−t²)>t−s, which gives f_R(t)<s/2. Since f_R is increasing, no later square can reach these vertices, even in the high-endpoint role.

The interval length is at least the integer t−s=2k+1. Thus even after removing isolates the graph has no spanning Hamilton path at every R≥144. At 144 there are 43 leaves in this band, numbered 28–70; at 1,440 there are 79, numbered 5–83. This is not a claim about the original, uncut square-sum graph.

On the first slice a signed odd Collatz edge with exponent a solves 3u+sign=2^a v and u+v=s. For each a and sign this determines at most one oriented pair, and a≤floor(log₂(3R+1)). Thus at most 2 floor(log₂(3R+1)) of the listed leaves can even have a signed odd Collatz edge as their only exit. The concrete bands at 144 and 1,440 have **zero** such exits. Their many forced square-sum neighbors do not create signed descent branches.

## Chan–Pak interface: the cap is not even a poset incomparability graph

The [Chan–Pak tournament/poset counting interface](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) does not automatically transfer to a square-sum cap via interpreting allowed unordered pairs as incomparable. In fact this direct interface fails for every R≥2,401.

Use consecutive squares A=k², B=(k+1)², C=(k+2)² for the same k as above. The alternating six-step path
```
x, A−x, C−A+x, A+B−C−x, C−B+x, B−x, x
```
has cyclic square labels A,C,B,A,C,B. Choose an integer x within k of k²/2. All vertices differ from k²/2 by at most 6k. They are positive and all their pairwise radius norms are at most √2(k²/2+6k)<(k−1)²≤R for k≥50. Thus the six prescribed edges lie in the cap. The other three opposite-parity pair sums are (k−1)²−4, (k+3)²−4 and (k+1)²+2, none a square. For the six same-parity pairs, every sum is in [k²−12k,k²+12k], which contains at most 14 squares for k≥50 by comparison with (k−7)² and (k+6)². Each of those sums has slope ±2 as x varies, so being a square removes at most 84 choices altogether. Coincidence between vertices on opposite shores removes at most nine further choices, and the three offsets on either shore are distinct. There are at least 2k≥100 candidate integers, so some choice gives an **induced C6**.

Its complement consists of two triangles linked by a perfect matching. In a transitive orientation any matching edge must go from the source of one triangle to the sink of the other: an incoming edge to its tail or an outgoing edge from its head would force a nonexistent cross edge. At most two matching edges can be so oriented; there are three. The complement is therefore not a comparability graph, and the cap cannot be an incomparability graph. At 1,440 an explicit induced cycle is (92,1352,248,1273,171,1429); its labels are 1444,1600,1521 repeated twice. This obstruction does not address the conjecture by other constructions, such as adding a routing gadget or using a tournament that is not the direct pair model.

The six-cycle also demonstrates the difference between a point-count and a marked read: each signed label contributes once with each sign, so its affine transport and signed label count both vanish even though the named graph contains a nontrivial induced cycle.
