# Tournament dictionary I: score, Petersen geometry, and the matching-flip spectrum

**Status:** PROVED (matching recognition, clock wall law, Fourier diagonalization);
FINITE-EXACT (joint order-five spectrum); OPEN (transfer questions).
No claim of literature priority. These are entries in a working dictionary,
not claims that the source problems are equivalent.

## 0. Conventions and inheritance

Use the [corrected metagraph explainer](../../03-artifacts/explainers/09-metagraph.md):
G_n is the single-arc-reversal graph of tournament isomorphism classes, with
A000568(n) vertices. The blue/black path-complement incidence multigraph is a
different object. We use a weighted move operator on the ordinary classes:
each permitted labelled flip set is counted once, so quotient multiplicities
and loops are retained. We do not take the square of the simple quotient
adjacency and call its entries physical two-flip counts.

The inherited Fourier correspondence is the signed-coordinate treatment in
[the even-graph transfer note](tournament_even_transfer_20261011b.md), based
on [Royle et al., Thm. 1.1](https://arxiv.org/html/2204.01947v2). “Even”
means automorphism-even in that paper, **not** even vertex degrees.
The nearby [Paley sparse-edit result](paley_sparse_flip_rank_nemenyi_20261210/README.md)
already notes that score distance detects disjoint edits from a regular center;
its bordered-rank detector handles balanced cycle edits. This note uses
score for an exact move-recognition statement, and retains the move family
as a spectral observable, rather than analyzing another individual Paley center.

## 1. Score transport: disjoint edits saturate the budget

**Objects:** tournaments, with outdegree as vertex charge. **Move:** flip a
set F of k distinct unordered pairs. Record F separately from the walk used
to make the flips. Orient F as it was in the source. The score change at
each vertex is indegree minus outdegree in this directed discrepancy.

For any center, the score change is supported on at most 2k vertices, with
equality if and only if F is a matching. Indeed every changed vertex is
touched, there are at most 2k touched vertices, and equality in the latter
bound means no shared endpoints. All touched vertices then change by ±1.
The same test descends to the **unmarked** metagraph if the center is regular:
the destination's score multiset tells us exactly how many scores differ
from the common center score. Matching edits are geodesic there, also after
converse folding: each move changes the L1 distance to the common center
score by at most 2, and the matching achieves 2k. The support-count test is
stronger than L1 saturation as a recognition predicate: flipping two arcs
with the same tail also attains L1=4 but touches only three scores.

**Hostile case:** reversing a directed triangle preserves every score. The
score transport loses the cycle component. For instance the Paley note's
five-cycle reversal has quotient distance five despite zero score change.
Its rank sidecar is complementary, not interchangeable with score.

## 2. Geometry: the disjointness of moves is Petersen, not the metagraph

At the cyclic regular order-five tournament T, take labels in Z/5 and point
i towards i+1 and i+2. The ten possible first flips are the ten pairs of
labels. Join first flips when they commute **and have disjoint endpoints**.
Commutation by itself holds for every different pair of flips and gives K10.
Endpoint disjointness instead gives KG(5,2), the Petersen graph. Each edge
is one allowed two-flip matching, or one square at T with opposite corner
at score-support four. The whole class metagraph G_5 has 12 vertices, not 10.

An explicit geometric model is a rotation about a face axis of a regular
dodecahedron, or about the corresponding vertex axis of its icosahedral dual.
Number the five corners of the face cyclically. Chords of types
A_i={i,i+1} and B_i={i,i+2} form the two rotation orbits. Disjointness
gives A_i--A_(i±2), B_i--B_(i±1), and A_i--B_(i+2).
These are two pentagonal rails attached by a matching; the rail orders run
with different steps under the common rotation. On three corner labels
the same pair rule yields three vertices and zero edges, on four it yields a
matching, and on five it first becomes cubic. This is a concrete 3→5
threshold, not an identification of the C5 Moore graph with G_5.

The planar tiling controls are local flags of type {p,q} (p sides, q faces
at a vertex): triangular {3,6}, square {4,4}, hexagonal {6,3}.
All satisfy 1/p+1/q=1/2; Euler's formula for a regular spherical map gives
1/p+1/q>1/2, retaining precisely {3,3}, {3,4}, {4,3}, {3,5}, {5,3}
for p,q≥3. Duality swaps p and q. Thus tetrahedral and square/octahedral
axes are controls of orders 3 and 4; the dodecahedral/icosahedral pair
supply the actual fivefold orbit in this construction. The tiling flags
determine the curvature and duality test here, not an isomorphism from
three plane tilings onto five solids.

**Arithmetic sidecar:** [the level-11 marked lift calculation](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md)
has an actual projective order-five Frobenius action on five moving lines
in its stated sector. Choose one moving line and enumerate its orbit by
Frobenius powers; this gives the same Petersen graph on unordered pairs,
canonically up to moving the chosen origin. The correspondence is of
C5-sets and preserves disjointness. It does not identify those lines
with crystalline Hodge lines or transport Frobenius probabilities to
tournament classes.

## 3. Fourier translation: the matching spectrum sees beyond edge count

Fix an orientation of each pair for coordinates and set X to be a simple
graph on the same labelled vertices. Its Walsh vector is the product of the
tournament orientation signs over E(X). Relabelling permutes these vectors
with a sign, namely the orientation reversal sign on the support.
On a graph-isomorphism orbit the invariant subspace is one-dimensional
exactly when all its stabilizers act with positive sign: the signed orbit sum
then spans it. If a stabilizer has negative sign there is no invariant
coefficient on that orbit. Thus the automorphism-even graph types index
a basis of the class-function space. This is a linear basis dictionary,
not a bijection on objects preserving paths.

Let A sum all single flips and D_k sum flips of all size-k matchings. A
translation by F acts on Walsh vector X by (-1)^|F ∩ E(X)|. So the weighted
quotient has simultaneous eigenvalues

    A: binom(n,2) - 2|E(X)|;
    D_k: sum over size-k matchings F of (-1)^|F ∩ E(X)|.

In particular write m=binom(n,2), d=binom(n-2,2), k0=|E(X)|, and take
D_2 on KG(n,2). A disjoint pair contributes negatively precisely when it
crosses the cut E(X) | (E(K_n) minus E(X)). Hence

    lambda_2 = 3 binom(n,4) - 2 cut_KG(n,2)(E(X))
             = 3 binom(n,4) - 2d k0 + 4 binom(k0,2)
                 - 4 sum_v binom(deg_X(v),2).

The last line uses that two distinct pairs meet at at most one vertex.
At n=5 a star K1,4 and a four-cycle with isolate are both automorphism-even:
orient the star outwards, and orient the cycle consistently (any reversal
of the chosen cycle orientation reverses four arcs). They both have A
eigenvalue 2, but D_2 gives respectively -9 and -1. Therefore D_2 is not
a polynomial in the ordinary weighted flip operator, even *after* passing
to tournament classes. The full order-five computation leaves collisions:
there are 12 common Walsh lines but only 10 distinct (A,D_2) pairs. The
two distinct four-edge graphs reaching D_2=-1 are C4 plus isolate and the
five-vertex tree with degrees (3,2,1,1,1). Adding larger matching operators
does not resolve these collisions at order five, since no such matching fits.

**Check:** exact enumeration of 2^10 graph masks under 5! permutations;
the sorted (edge count, D_2 eigenvalue), with multiplicity, are
[[0,15],[2,3],[3,-3],[4,-9],[4,-1],[4,-1],[4,3],[5,1],[6,-5],[6,3],[6,3],[8,7]].

    from itertools import combinations, permutations
    E = list(combinations(range(5), 2))
    D = [(i,j) for i,j in combinations(range(10),2)
         if set(E[i]).isdisjoint(E[j])]
    actions = [[(E.index(tuple(sorted((p[u],p[v])))), p[u]>p[v])
                for u,v in E] for p in permutations(range(5))]
    result = []
    for mask in range(1<<10):
        support = [i for i in range(10) if mask>>i & 1]
        minimum, even = mask, True
        for action in actions:
            moved = sum(1<<action[i][0] for i in support)
            minimum = min(minimum,moved)
            if moved==mask and sum(action[i][1] for i in support)%2:
                even = False
                break
        if even and mask==minimum:
            val = sum((-1)**(((mask>>i)^(mask>>j))&1) for i,j in D)
            result.append((len(support),val))
    print(sorted(result))

## 4. Arithmetic wall transport: matching moves are one genuine clock sector

Use the half-turn comparator from
[the marked Lonely Runner chamber walk](../../07-reflections/lrc-a000568-marked-chamber-walk-s510.md):
away from ties use the sign of sin(2π(v_i−v_j)t), with pairwise distinct
integer velocities. At a positive rational wall t=a/(2q), gcd(a,q)=1,
a pair reverses exactly when its velocities agree mod q. Every zero is
simple since its frequency is nonzero. The flip packet is therefore a
disjoint union of cliques on residue classes, a matching iff each class
has size at most two. This is an arithmetic restriction on the matching
operator; it does not say the clock samples matching moves uniformly.
The three-edge competing sector is a triple collision, not three
independent toggles.

**Worked examples:** at q=5 the speeds (0,1,2,5,6) give the two disjoint
flips {0,5},{1,6}; at q=7 the triple (2,-5,3) gives just the pair {2,-5}.
The latter's differences have gcd 1, so it has no full collision for q>1.
The triple (-1,5,-7) has difference-gcd 6, so its full triangles occur
exactly for q=2,3,6 among q>1. This compares the triples as clock ports,
not as interchangeable instances of their other archived problems.
A matching/triangle label remembers the packet shape but forgets the
stationary observer, the wall order, and the time to the nearest safety
boundary. It does not detect a lonely witness.

**Next test:** average the matching-flip operator only over residue packets
realizable by one fixed speed row, keeping observer and actual wall time.
Compare two rows with the same unmarked packet histogram but different
marked-safe target histograms. That either produces a usable extra spectral
coordinate or identifies exactly what data must remain outside the quotient.
A second, independent test is whether a signed circuit-flip operator splits
the surviving order-five Fourier collisions while retaining a usable
analogue of the Paley balanced-cycle detector.

## 5. Totient donors: a necessary partial order, not an artificial tournament

The [single-donor inverse-totient calculation](riemann_carmichael_43_row_single_donor_classification_20261211.md)
lists edits where adding a previously omitted prime p consumes the
factor p−1 in the target totient. For a squarefree optional donor, the
prime-factor exponent vector of p−1 is an exact *resource charge*.
The intrinsic comparison from charges is divisibility, or componentwise
dominance, with ties and incomparabilities left visible. For example
13−1=2²·3 and 19−1=2·3²: the first donor fits budget (2,1) and the second
fits (1,2), in 2- and 3-exponents. Neither dominates uniformly even though
the 2-exponent alone always ranks 19 ahead. Pairwise dominance is not a
tournament, and matching independent-looking moves can still overdraw a
shared budget. The residual vector and the already-used primes must stay
as sidecars. A useful follow-up is to identify strata where the residual
chart makes the donor costs comparable without destroying the partner
construction. This dictionary entry gives no new bound on singleton fibers.
