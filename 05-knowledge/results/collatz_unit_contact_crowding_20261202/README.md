# Collatz as a unit-contact tournament: realization versus crowding

2026-12-02. Exact realization and obstruction theorems. Not a proof of Collatz or a new chromatic bound for the plane.

This extends the repository's [unit-distance flip tournament](../../../07-reflections/unit-distance-tournament-hampath-flop-s625.md), the [physical-versus-projected contacts](../moore57_quadratic_tensors_20261125/HADWIGER-NELSON-PHYSICAL-SLOTS.md), and the [ordered SCC carry construction](../collatz_scc_tournament_rewrite_20261202/README.md). The Hadwiger–Nelson lesson is that existence of a geometric realization and existence of a realization from a single reusable stock of local moves are different tests. Compare [de Grey's actual unit-distance graphs](https://arxiv.org/abs/1804.02385). For more powerful arithmetic inverse-tree methods than needed here, see [Krasikov–Lagarias](https://arxiv.org/abs/math/0205002).

## Exact unit contacts do not see termination

Every countable simple pseudoforest has an induced unit-distance realization in the plane. Here a connected component can have at most one simple cycle. For a cyclic component start with its regular unit-side polygon: nonconsecutive vertices have distance >1. For a tree start with any root. Attach the remaining vertices in an enumeration respecting parents. Each new vertex has a circle of choices and only finitely many forbidden positions from vertices already placed: overlaps are forbidden, and two distinct unit circles intersect in at most two points. At a tree attachment one may restrict the position to any open arc around its parent. Components can also be interleaved, adding each new root or translated cycle generically against existing points. Formally, enumerate all vertices and for each not yet placed first include the finite parent path up to its root or already placed ancestor; this leaves only finitely many earlier points at every stage.

Consequently the loop-free underlying simple graph of the shortcut map (even x -> x/2, odd x -> (3x+1)/2) has an exact unit-distance realization regardless of termination. An outdegree-one graph has at most one undirected cycle per component: each simple cycle consumes the outgoing arc of all its vertices, and a shortest path joining distinct cycles would require more outgoing arcs than its internal vertices can supply. The 1 <-> 2 cycle becomes an undirected edge. Geometry alone does not record which way an edge was traversed. Even a forward-infinite nonrepeating ray passes this realization test.

Any finite portion can also be stored in a literal tournament tiling: insert a new noncontact separator between every consecutive pair of data vertices in a chosen order. Reverse exactly the unit edges from the transitive order and leave all separator incidences forward. No reversal touches the prescribed Hamilton path. Given that marked path, the reversed tiles recover exactly the unit contacts. The order is part of the representation; it is not claimed recoverable from the unmarked tournament. Alternatively the ordered SCC word gives the individual Collatz state as an unlabelled tournament, and the units represent its transitions. Neither form by itself proves a descent.

## A forced expanding tree that already terminates

For odd x coprime to 3, let y=(2^a x-1)/3. Exactly two exponents a in {1,2,3,4,5,6} yield positive odd integral y coprime to 3. Indeed 2 has order six modulo 9; the three exponents with 2^a x = 1 mod 3 give residues 1,4,7 mod 9 in some order. Drop residue 1; residues 4 and 7 yield one child of each nonzero class mod 3. Since 3y+1=2^a x and x is odd, the first odd successor of y is x, after precisely a shortcut steps. Start at x=5, which goes to 1 and never returns to 5; unique forward odd successors give two distinct children at every node and forbid repetitions across generations. This gives 2^r endpoints within shortcut distance R=6r of 5, all already known to reach 1. The replay checks the whole residue rule and exhausts generation 16.

### Euclidean separation fails exponentially

If every shortcut move is a physical unit edge, the endpoints above lie in a disk of radius R. If their minimum separation is s, disjoint disks of radius s/2 about the endpoints give
\[
s\le \frac{2R}{2^{r/2}-1}.
\]
The same argument in fixed dimension d gives s <= 2R/(2^{r/d}-1). Uniform separation fails even when crossings and extra contacts are allowed. In particular no single fixed uniformly discrete substrate (including the triangular lattice or a finite union of its rotated/translated copies if required uniformly discrete) suffices. A finite union of lattice copies also fails without uniform separation, because each lattice copy has only O(R²) sites in the disk.

### Even a nondiscrete finite direction alphabet fails

Suppose the radius-R inverse paths use K unoriented displacement vectors. Each endpoint is the root plus a sum of at most R generators from the 2K signed vectors. Therefore there are at most binomial(R+2K,2K) endpoint positions. This uses commutativity of translation, not lattice discreteness or irrationality. For R=6r it forces K>R/100: if 2K <= R/50, the estimate binomial(R+m,m) <= (e(R+m)/m)^m, monotone in m for fixed R, bounds the count by (51e)^(R/50)<2^(R/6). K=0 is immediate. Thus even allowing arbitrary rotations, the number of distinct directions used on these finite witnesses must grow at least linearly in shortcut radius.

Both impossibilities survive representing one shortcut by a bounded-size unit gadget, or allowing polynomially many unit moves per inverse path (the linear direction bound is specific to R=6r). More specifically, every reverse branch here has bit width O(r), since y < (64/3)x; the forward path segments never exceed 64x. The ordered SCC transducer takes O(r) local moves per shortcut along such a chain. Thus even a uniform planar rendering of each carry rewrite by bounded-size gadgets would place all 2^r distinct terminal boards inside radius O(r²). They still cannot be uniformly separated, and any fixed displacement alphabet still gives only polynomially many possible terminal locations.

## A proof-design consequence

Pure unit-edge existence is too weak: it also accepts an infinite forward ray. Uniform separation or a fixed palette of translation steps is too strong: it rejects a tree entirely inside the known basin of 1. The geometric object worth trying next is a *joint boundary state* (e.g. actual placement plus marked carry ports or a direction in a changing local frame), with a rank that reads the forward rewrite and not mere packing density. In the Moore work a projected contact lost compatibility with other centers; here quotienting all moves to a commutative stock of translations loses exponentially many histories. These are distinct obstructions, but both identify the precise information the compression discarded.

Replay: node replay.js.
