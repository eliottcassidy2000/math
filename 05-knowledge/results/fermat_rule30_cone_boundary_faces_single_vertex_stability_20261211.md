# Rule 30 cone: complete boundary faces and stability under one rotation change

Fermat 318 · 2026-12-11

The six minimal-period surface types yield different open-cone
boundaries. The second rectangular type gives a substantially smaller
genus upper bound, found independently by [Shannon](https://github.com/eliottcassidy2000/math/commit/ee27926aa9fcc5bf84cb2d4d3e13d1ffd5643d72).
Here the full face census also proves a local obstruction: **changing
the cyclic order at any one vertex cannot save a handle**, at any depth.

## Rotation and exact face census

Let W_T={(x,t):0≤t≤T, |x|≤t}, T≥2. Darts 0,…,5 have displacements
(−1,1),(0,1),(1,1),(1,−1),(0,−1),(−1,−1). A successor word lists the
image of labels 0,…,5 under the cyclic successor. Use the following
four words, indexed by (x mod 2)+2(t mod 2), then discard unavailable
darts at each vertex.

    T even: 140253 / 241530 / 123450 / 501234
    T odd:  123450 / 501234 / 140253 / 241530

The resulting face multiset is

* 3T(T−1)/2 quadrilaterals;
* floor(T/2) hexagons;
* one remaining face of length 6ceil(T/2).

Lengths count darts: a face may repeat a vertex. At T=2 the last
face also counts as a length-six face, distinct from the listed
sloping-side hexagon. With V=(T+1)^2 and E=3T², Euler gives exactly
floor((T−1)^2/4) handles for this embedding, and therefore this
quantity is an upper bound on minimum genus. The saving from the
previous floor((T(T+1)−2)/4) construction is 3T/4+O(1).

## Full boundary certificate

Across an edge, take the next available dart after its opposite in
the arrival cyclic order. For the intact quadrilaterals, let u be
the minimum time in the face. Walking the six parity/dart cycles
of the infinite rotation gives the following table. An entry
(r,h,L,U) describes one template with u≡r mod 2, time span h,
and horizontal translations by even j in [−u+L,u+U].
These bounds are just the intersection of −t≤x≤t at the four
vertices of the translated template.

    T even: (0,2,0,0), (0,1,1,0), (1,2,−1,−1),
            (1,2,0,0), (1,1,1,0), (0,2,−1,−1).
    T odd:  (1,2,1,1), (0,1,1,0), (0,2,0,0),
            (1,1,1,0), (0,2,−1,−1), (1,2,−2,−2).

For either parity this gives u faces of span one and 2u+1 of
span two, when u+h≤T. The total is (T−1)(3T/2−1).
The following additional face words are directly verified by the
clipped-successor rule:

* Top squares: word 2404 starting at (x,T−1) for even
  x with −T+1≤x≤T−2. These T−1 walks were not intact faces.
* Even T side hexagons: from (−u,u) for u=0,2,…,T−2,
  use 100433, except the last uses 104033.
* Odd T side hexagons: from (u,u) for u=1,3,…,T−2,
  use 122455, except the last uses 124255.
* Remaining face, even T: start at (0,0); take 2 repeated T times,
  then 5154 repeated T/2 times.
* Remaining face, odd T: start at (0,0); take 0 repeated T times,
  then 3134 repeated (T−1)/2 times, then 31245.

For checking the words without an unbounded search: each repeated
four-step segment of the remaining face advances two levels toward
the seed with the same parity and offsets from the sloping side.
The only distinct transitions are the terminal corner and the seed,
where the words give the relevant different successors. The side
hexagons have the same local offsets every two rows with the last
hexagon using its separate top-boundary word. These cycles are
distinct: intact and new squares are distinguished by which ones
skip an outside dart; new squares by their top position; side
hexagons by their minimum time/start; the remaining face follows
the opposite side from the side hexagons. Their lengths sum to
6T², the full number of darts, so none are missing.

## A single vertex cannot improve this embedding

The intact and new squares are simple; all side hexagons are simple
except the last, which repeats exactly one vertex on its own side.
The remaining face repeats some vertices on the opposite side
(and, for odd T, the seed), but repeats each at most once, directly
from its word. In particular the vertex repeated by the last
hexagon is not a repeated vertex of the remaining face. Therefore
at every vertex of degree d, the d incidences there belong to at
least d−1 distinct faces.

If one replaces a vertex's cyclic order, only its incident faces
can be cut and rejoined. At most d new face cycles can meet the
changed vertex, since each requires an incident outgoing dart.
No affected cycle can avoid the changed vertex altogether, since
all successors away from it are unchanged. Thus the face count
can rise by at most one. But it changes by an even integer, since
the orientable Euler characteristic is even and V,E are fixed.
No single rotation change can increase the face count and lower
genus. This does not rule out coordinated changes at two or more
vertices or prove unrestricted optimality.

## Finite comparison

Tracing all faces for the 48 index-four periodic rotations and all
99 depths 2≤T≤100 (4,752 cases), the least genus was always the
value above. At depths 2 and 3 twelve rotations attained it, and
at every tested depth ≥4 eight rotations attained it; examples
include a skew rotation with a different boundary face multiset.
Only the explicit construction and one-vertex stability above
are claimed for unbounded T. The total finite census is not a
lower bound on arbitrary rotation systems.
