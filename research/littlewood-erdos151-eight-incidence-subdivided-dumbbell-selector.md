# Erdős 151 incidence eight: the subdivided dumbbell is removable

2026-12-23. Motivated by Cauchy's [incidence-seven theorem](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70).
The unrestricted Erdős problem remains open.

## Theorem (a new mixed local-link class)

A triangle palette is a 3-uniform hypergraph H. Color its used
unordered pairs red/blue so every triple has both colors.
Such a selector exists whenever every nonempty vertex link is one of:

* K = K4.
* B = bowtie (two triangles sharing a vertex).
* D = two disjoint triangles whose distinguished connectors are joined
  by one edge.
* D2 = the same dumbbell, but subdivide that connector edge once:
  the two triangles are connected by a length-two path.

K,B,D were handled by the peer's earlier result. D2 has incidence eight
and is genuinely not universally extendible as an isolated link
(two of the 256 precolorings fail). This theorem permits arbitrary
mixing of D2 with K,B,D. It does NOT yet handle crossed bowtie X mixed
with D2 or the other new eight-edge link types.

### 1. K components still isolate

Call pair codegree 2 light, 3 heavy, 4 matched. Every pair from a K
vertex v is heavy, hence it cannot touch B (whose codegrees are 4 or 2).
Let W be its four neighbors. For w in W, the link of w contains v
adjacent to the other three members of W. If w is K, its induced link
on W minus w contains all three edges. If w is D, v is a connector and
those three vertices are its two paired leaves and the other connector;
the only edge among them joins the leaves. If w is D2, the three vertices
are the two paired leaves and path midpoint, again with exactly one
edge among them. Therefore the 3-uniform hypergraph induced on W has
degree 3 at k=number of K neighbors and degree 1 at all others.
Its degree sum 4+2k is divisible by 3, so k=1 or 4. At k=1 it would have
only two triples yet a vertex of degree 3, impossible. Thus k=4;
all five vertices exhaust their links in K5. Color complementary
five-cycles. These components are isolated.

### 2. B-block reduction also survives D2

Each B vertex has one unique matched neighbor, also B. For M={u,v},
the four outside neighbors are the same, since codegree uv=4.
At every outside neighbor w, the pair u,v appears as adjacent light
vertices in its link. In B, D, and D2 such a light-light edge is
necessarily the two paired leaves of a triangle around a single
connector w'. (The D2 midpoint has only heavy link neighbors.)
Thus triangles uww' and vww' also occur. The two light codegrees
at uw,vw imply that the outside matchings of u and v coincide;
M and {w,w'} form all four tetrahedral faces.
The outside pair either consists of two B partners or is a heavy
D/D2 edge. Color the matched B edges red; between B pairs color
all cross edges blue. Between a B pair and a heavy D/D2 edge,
color a cross perfect matching red and the other cross matching blue.
All four faces now have both colors, independently of the heavy
edge's later color. Light cross edges have codegree two exactly
within that tetrahedron, so no assignment interferes.
The only remaining used pairs lie on D/D2 vertices.

### 3. The heavy cycles now have an invisible seam

Every D or D2 vertex has exactly two heavy neighbors: the two
connectors in its own link. Hence the heavy graph on D/D2 is 2-regular.
At D its two heavy neighbors are adjacent in its link, giving a
heavy wedge triangle. At D2 they are not adjacent: the path midpoint
separates them. Thus the latter admits a monochromatic heavy wedge
without forcing any triangle at that center.

On each even heavy cycle alternate. On an odd cycle which contains
a D2 vertex, alternate except at one named D2 vertex, so every
actual D wedge is mixed. A heavy 3-cycle with an actual T3 triple
must have all vertices D; color it nonmonochromatically.
A 3-cycle containing D2 cannot contain any D (one D would force T3,
contradicting its D2 neighbor), and admits the same invisible defect.
On every other all-D odd cycle choose one named D wedge, and keep
the cycle's phase freely flippable. This creates one forced light
edge per such cycle, opposite its equal heavy colors.

### 4. Exact new light seam table

Write Tj for a residual all-D/D2 triangle with j heavy pairs.
A light pair ab has exactly two residual triples. In the link at
either endpoint, its other endpoint is a leaf (one adjacent heavy
and one adjacent light) or the midpoint of D2 (two adjacent heavy).
A B block cannot contain such a D/D2 light pair, so both triples
are residual. If r is the number of midpoint roles of ab, the
possible unordered triple types are exactly:

    r=0: (T0,T2) or (T1,T1)
    r=1: (T1,T2)
    r=2: (T2,T2).

Indeed the total number of heavy incidences at the two endpoints
across the two triples is 2+r. Each Tj at a light pair contributes
exactly j. If either endpoint is a midpoint, both triangles
have a heavy edge, giving the latter two rows.

A forced T2 edge has its heavy center on an all-D odd cycle, so
both endpoints of its light edge are D, not D2; hence its mate
is T0, never T1 or T2. Consequently **every new midpoint seam is
automatically free of forced T2 edges**.

All T0 triangles have three edges paired with T2, as before. If
any edge is free, assign its free colors to avoid monochromaticity.
If all three are forced, the three forced wedges come from distinct
all-D odd cycles, each with one defect only. Choose their independent
phases to avoid equality; these decisions do not interact with any
other T0, because a forced wedge has exactly one mate. Assign all
T2/T2 edges arbitrarily (neither can be forced).

Finally the T1 constraint system consists of paths and cycles:
its nodes have two light ports, a T1/T1 light edge connects two nodes,
a T1/T2 light edge is a free dangling port. Color the light edges
alternately along each path, including dangling ports. On an even
cycle alternate; on an odd cycle choose one defect node and make
its two equal light colors opposite the already colored heavy edge.
Every T1 triangle has both colors. This exhausts the residual
triangles and proves the theorem.

In fact the same argument shows every D2 midpoint flag is charged
to a real T2 triangle: r=1 seam costs one, r=2 costs two. Thus
#D2 <= #T2 <= #D (after B removal, count only residual D/D2).
All-D2 palettes are impossible before coloring.

## 5. Complete local eight-edge extension census

For a minimal nonselector, every used pair has codegree >=2 and each
nonempty link fails universal extension. The following exact enumeration
contains every NEW connected 8-edge failure type. Each edge ab is lexicographic
order, a bit of value c forbids assigning c at both endpoint variables.
Enumerate all 256 edge signings and all 2^v vertex assignments.

```json
[
  {
    "v": 5,
    "degree": [
      4,
      4,
      3,
      3,
      2
    ],
    "edges": "01 02 03 04 12 13 14 23",
    "failing": 36,
    "witness": 20
  },
  {
    "v": 5,
    "degree": [
      4,
      3,
      3,
      3,
      3
    ],
    "edges": "01 02 03 04 12 13 24 34",
    "failing": 24,
    "witness": 28
  },
  {
    "v": 6,
    "degree": [
      5,
      3,
      2,
      2,
      2,
      2
    ],
    "edges": "01 02 03 04 05 12 13 45",
    "failing": 14,
    "witness": 56
  },
  {
    "v": 6,
    "degree": [
      4,
      4,
      2,
      2,
      2,
      2
    ],
    "edges": "01 02 03 04 12 13 15 45",
    "failing": 4,
    "witness": 92
  },
  {
    "v": 6,
    "degree": [
      4,
      3,
      3,
      2,
      2,
      2
    ],
    "edges": "01 02 03 04 12 15 25 34",
    "failing": 12,
    "witness": 28
  },
  {
    "v": 6,
    "degree": [
      4,
      3,
      3,
      2,
      2,
      2
    ],
    "edges": "01 02 03 04 12 15 34 35",
    "failing": 10,
    "witness": 28
  },
  {
    "v": 6,
    "degree": [
      3,
      3,
      3,
      3,
      2,
      2
    ],
    "edges": "01 02 03 12 13 24 35 45",
    "failing": 6,
    "witness": 97
  },
  {
    "v": 6,
    "degree": [
      3,
      3,
      3,
      3,
      2,
      2
    ],
    "edges": "01 02 03 12 14 34 35 45",
    "failing": 8,
    "witness": 82
  },
  {
    "v": 7,
    "degree": [
      4,
      2,
      2,
      2,
      2,
      2,
      2
    ],
    "edges": "01 02 03 04 12 35 46 56",
    "failing": 2,
    "witness": 99
  },
  {
    "v": 7,
    "degree": [
      3,
      3,
      2,
      2,
      2,
      2,
      2
    ],
    "edges": "01 02 03 12 34 45 46 56",
    "failing": 2,
    "witness": 108
  }
]
```

Enumeration audit: enumerate each 8-edge subset of K_v, v=5,6,7;
filter minimum degree>=2 and connectedness; canonicalize by trying all
permutations within groups of equal degrees, with groups ordered by
decreasing degree. Labeled connected counts 45,2805,11340; canonical
counts 2,11,8, of which 2,6,2 fail. At v=8 all degrees2, hence only cycle
C8 if connected, universally extendible by alternating vertex bits.
Disconnected 8-edge minimum-degree-two links cannot contain a failing
component: each component has at least three edges and every failing
component from incidence<=7 needs at least six. (At most five edges
per component in this case.) D2 is the final degree sequence
(3,3,2,2,2,2,2) with edge mask108 failing.
The two isolated locally failing signings are complements, forcing
opposite connector values and conflicting requirements on the midpoint.

The ten new bad link types are a finite front for incidence eight.
Our result closes D2 mixed with K/B/D. Cauchy's max-seven result closes
X mixed with K/B/D absent all new types. The remaining interfaces,
including X/D2, need genuine structural work.

## Three archival directions

* [S76 linearization defect](../07-reflections/the-linearization-defect-is-the-mu-greater-than-M-locus-kps-S76.md):
  an odd phase slip can be harmless if a named seam is unconstrained.
* [Higher-kernel two-port histogram tomography](frieze-higher-kernel-two-port-histogram-tomography.md):
  retaining both midpoint flags identifies the exact T1/T2/T0 seam
  table; a scalar codegree count forgets which side is free.
* [Rule90 cyclic two-port rank](hardy-crypto-note-050-rule90-cyclic-two-port-rank.md):
  a second read at a named site resolves a blind direction. Here an
  actual missing wedge, rather than a parity statistic, is the exact
  location where the odd-cycle defect can be hidden.
