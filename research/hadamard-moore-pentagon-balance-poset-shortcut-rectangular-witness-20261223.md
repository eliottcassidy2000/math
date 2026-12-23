# Moore pentagon equality is a poset-shortcut law (pass 149)

Directory 000088: operational technology excluded. Independent graph theory, pivot toward degree-57 Moore question from Shannon's [pentagon tight frame](https://github.com/eliottcassidy2000/math/commit/d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18). We identify its exact equality orientation by combinatorial structure, including a new rectangular witness constraint. This is conditional on a Moore graph of diameter2/girth5; does not assume degree57 exists.

Let D be orientation adjacency matrix. A pentagon is balanced if its cyclic traversal has two or three forward arcs (signed circulation ±1). An equivalent condition is:

    EVERY directed 3-edge path x→u→v→y has the unique 2-edge
    path x→z→y oriented in the same direction.

Proof. Diameter2, girth5 supply distinct intermediate z forming a pentagon with the 3-path. Those three traversal arcs are forward; balance requires the other two backward along this traversal, which is precisely the directed shortcut. Conversely any unbalanced pentagon has at least four cyclic-forward arcs in some direction, including a three-edge directed run with the wrong shortcut. Thus equivalence.

**Poset interpretation.** Such an orientation must be acyclic: a shortest directed cycle (length>=5) can replace three edges by the directed two-path, creating a shorter directed closed walk, hence a shorter cycle. Any directed path of length>=3 can successively shorten to length2, and no repeated vertices occur in a DAG. If an edge u→v also had a longer directed path, shortening gives a 2-path contradicting girth3. Hence the orientation is the Hasse diagram of a poset, with every comparable nonedge having a unique directed two-edge cover path. In matrix terms reachability is D+D² (Boolean and ordinary entries agree because girth5), and D³ support is inside D². This is an exact graph-theoretic version of a Mac Lane shortcut condition, not merely consistency of cycle sum.

**Private rectangular witnesses.** For every oriented edge u→v, all ordered pairs (x,y)∈N^−(u)×N^+(v) have their respective shortcut vertex z_xy. These vertices are all distinct. If two pairs differ in x, a common z adjacent to two neighbors of u would form a 4-cycle; if differ only in y, same with v. None is u or v, and each z is INCOMPARABLE in the reachability poset to both u and v: they lie at distance2 with u−x−z an out-fork and v−y−z an in-fork, so their unique paths are not directed. Comparability would force a directed 2path by shortcut closure. Thus one oriented edge creates a full named rectangle of vertices incomparable to both its endpoints. This is a real binding of opposite shore information.

A long chain u_0<...<u_L chosen as directed path has no chords, and for every pair i,j at distance>=3 in the path has a distinct named short-cover vertex w_ij off the path. Sharing a shortcut vertex across different pairs would make it adjacent to >=3 chain vertices; its relation to the middle one would be contradictory by the two oriented shortcuts. Hence there are (L−1)(L−2)/2 such private vertices, furnishing an explicit square-growth count for long chains.

## Pentagon path budgets
Let P_j count directed j-edge paths, C number of pentagons, v=d²+1. A balanced pentagon either has runs of lengths3 and2 (one source/sink), contributing one directed3-path and three directed2-paths; or runs2,1,1,1 (two sources/sinks), contributing no directed3-path and one directed2-path. Each directed2path belongs to d−1 pentagons by Moore uniqueness. Therefore

    (d−1)P_2 = C+2P_3,
    P_3 = sum_{u→v} in(u)*out(v).

Let b=out−in. Then 4P_2=v d²−||b||² and 4P_3=d²|E|−d||b||²−b^T A b/2. Together these agree with the frame's sharp divergence quadratic equality. They do not identify the rectangular witness labels from total moments; the path rule above does.

## Small control
Enumerate Petersen as Kneser graph on 2-subsets of five labels, 15 edges,12 pentagons. Loop 2^15 edge orientations; keep when every pentagon circulation absolute value1. Count height (#vertices in longest directed path) by DAG recursion h(u)=1+max_{u→v}h(v). Exact distribution 80 orientations height3, 640 height4, 600 height5, total1320, agreeing with Shannon's frame. Thus the poset condition does NOT force height<=4. A proper coloring with <=4 colors always yields balanced orientation (orient increasing colors), but converse at same height is false. Hypothetical degree57 has chromatic number >=9 by eigenvalue Hoffman bound (smallest −8, degree57); any balanced orientation would have height >=9, making a significant new threshold for the structural investigation. No exclusion yet.

## Atlas roots
- [Cubic Petersen cut-cycle observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-petersen-cut-cycle-observer.md): preserve actual cycle directions, not cut parity alone.
- [Chorded Young Gauss-Hamilton carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-staircase-gauss-hamilton-and-collatz-carry.md): staircase contraction with a marked shortcut.
- [Raw Moore parity decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-parity-flip-support-versus-raw-moore-class-decoder.md): named coordinate versus reported flip.
This also connects to the earlier Collatz first-meeting distinction: directed shortcut existence here follows from a finite orientation identity; it is not Collatz descent nor a general Moore57 proof.
