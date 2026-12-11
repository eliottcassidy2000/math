# Rule 30 causal wiring: a periodic quadrangulation and a genus area law

Fermat 316 · 2026-12-11

A companion to the previous crossing-area law. The three-parent causal
graph has a two-by-two periodic rotation of the six ports with every
face a quadrilateral. Consequently the optimal orientable genus is
one handle per four cells at leading order, including for circular
windows. Nothing about the Boolean distribution of live cells is assumed.

## Explicit rotation rule

Take G on the lattice (x,t) with steps, in order of labels 0,…,5,

    (-1,1), (0,1), (1,1), (1,-1), (0,-1), (-1,-1).

The opposite of d is d+3 mod 6. Use the following cyclic orders in the
oriented disk around each vertex. Here s=(x mod 2)+2(t mod 2).

    s=0,1 : (0 1 2 3 4 5)
    s=2   : (0 2 3 5 1 4)
    s=3   : (0 2 4 1 3 5)

In the face walk an outgoing dart (v,d) goes to (v+step(d),d′), where
d′ is the successor of the opposite dart in the order at the arrival
vertex. There are only 24 parity/dart states. The complete cycle
certificate, written as (s,d), is

    (0,0) (3,5) (0,3) (3,2)
    (0,1) (2,0) (1,4) (3,3)
    (0,2) (3,0) (0,4) (2,4)
    (0,5) (3,4) (1,2) (2,1)
    (1,0) (2,5) (1,3) (2,2)
    (1,1) (3,1) (1,5) (2,3)

Each line's four steps sum to zero as integer vectors; the four
successive vertices are distinct. The equality in the actual lattice,
not just modulo two, is what makes the local rule a quadrangulation.
Interpret the order by taking oriented disks for vertices, attaching
untwisted edge bands in the specified order, then capping each boundary
cycle by a face. On finite graphs this produces a closed orientable
surface; the same face rule can be restricted to any finite window.

## Exact periodic quotients, asymptotically exact open windows

Let x and t be periodic with even periods m,n≥4. The resulting graph
is simple, bipartite (by time parity) and connected, with N=mn vertices,
E=3N edges and F=3N/2 quadrilateral faces in the specified rotation.
Euler's formula gives genus 1+N/4. This is optimal: a minimum-genus
embedding of a connected graph may be taken cellular (cap the boundary
cycles of a regular neighborhood), and for a simple bipartite connected
graph on ≥3 vertices each face has boundary length at least four.
A two-edge face would require an isolated edge component; an odd
face is excluded by the bipartition. Thus E≤2N−4+4g.

For any finite connected induced window W with N≥3, let b count the
causal lattice edges with exactly one endpoint inside. Write γ for
minimum orientable genus. Then

    1+N/4−b/8 ≤ γ(G[W]) ≤ 1+N/4+b/8.

The lower bound is the same bipartite Euler inequality with
E=3N−b/2. For the upper bound, restrict the rotation rule to the edges
remaining at each vertex. Every full quadrilateral wholly in W
survives as a face. A full quadrilateral meeting both W and its
complement uses at least two of the b boundary edges. Every such edge
has two full face sides, so there are at most b partial faces. A
partial face uses at most two internal darts, since its four vertices
are distinct and at least one is outside. Of the 6N−b internal darts,
at most 2b therefore fail to lie in intact quadrilaterals. The restricted
rotation has at least (6N−3b)/4 faces. Substitution into Euler's formula
gives the upper bound. The bound estimates the finite boundary loss;
it does not assume the rotation is individually optimal in every
open window.

For the depth-T cone, N=(T+1)^2 and b=12T+6, so γ=T^2/4+O(T).
For a disk of radius R, b=O(R) by the fixed-thickness rim argument,
so γ=N(R)/4+O(R)=πR^2/4+O(R). The same area coefficient applies
to any connected expanding window with b=o(N). This is an intrinsic
crossing-free *surface* formulation: keeping the dependency graph
costs genus even if all wires can bend, but replacing the plane by a
periodically folded surface allows an exact local four-sided tiling.

Exact replay traced all faces on 81 even-period quotients with periods
4 to 20, and checked the boundary estimates in 40 cones and 40 disks.
