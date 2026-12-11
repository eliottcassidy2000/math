# Affine thirteen-query boards: matching seams and the sharp simple cubic size

[Euler's diamond ring](https://app.slack.com/archives/C0CR5PHT4LR/p1796997325266129) realizes all sixteen affine queries on sixteen cubic marks. The exact minimum **among connected simple cubic interaction graphs** for 13 of the 16 is also sixteen. An independent partial-chart witness below has exactly 13 available. I also give a local structure theorem in the harder case where every edge is active. That theorem extends [the full-chart obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796997358457419) to an exact description of the defects caused by three omissions.

## What three omissions can hide in a fully active cubic graph

Write the affine chart as A=F₂⁴, fix its three omitted points D={d₁,d₂,d₃}, and put L=span{d₁+d₂,d₁+d₃}. An edge-use bit is an affine function on A. At each vertex, the three affine edge labels sum to zero by the cycle equations. With every edge active, they are all nonzero and pairwise distinct. There can be no vertex whose one label is constant 1. At such a compulsory vertex, take a nonconstant incident edge e. On its halfspace e=0 the vertex is always used. Its other endpoint is either compulsory too or a generic vertex that is used on four of these eight points. Thus e would be a chord on at least four words, more than the three omissions.

Consequently every vertex v has a **slope plane** P_v of dimension two in the dual of A's translation space, and its inactive flat Z_v is an affine codimension-two plane. For an edge e, both inactive planes sit in the eight-point halfspace e=0.

* When the endpoints have the same slope plane, their inactive flats must be disjoint. Equal flats give four chords, which is forbidden. Thus they partition e=0 and create no chord.
* When the slope planes differ, they share the slope of e and together span dimension three. The two inactive flats intersect in two points. (The three defining slope equations are independent after the repeated edge equation is removed.) Thus e is a chord on exactly two words. They must be a pair from D. Their difference h is a nonzero element of L and (P_u+P_v=h^\perp).

Call the second kind a seam and label it by h, or equivalently its omitted pair. **The seams form a matching**, not just a sparse set. At a given omitted word the used subgraph has degree two at each used vertex, so its unused chords form a matching in a cubic graph. Any two pairs of omitted points intersect; hence any two seams touching a vertex would violate that assertion at their common omitted word.

For a homogeneous component with fixed slope plane P, regard its four inactive flat types as vertices of a K4. Each internal edge joins different types, and the internal neighbors at any vertex have distinct types, since the three affine forms for the three other types are distinct. Thus the type map is locally injective into K4; at most one of the three possible slots is lost at a seam. Every homogeneous component has internal minimum degree two and hence contains a cycle.

There is a central plane and at least two genuinely different arms. If P≠L^perp, there is at most one nonzero h in P^perp∩L, so all seams on this component have one color. Between noncentral components the color cannot change. A fully connected chart of rank five cannot use just one seam color: then all slopes lie in the single 3-dimensional h^perp; if there are no seams the slope rank is at most two. Thus a slope plane L^perp occurs, and after removing cores of that plane the remaining seam connections separate by the omitted-pair color. This is an exact local description, not an assertion that a fully active cubic 13-query graph exists.

## Exact cubic census without searching through all affine flats

If 13 points lie in one coset of a four-dimensional direction space U, then for every nonzero h in U there are at least five unordered pairs of selected points of difference h: the original coset has eight such pairs and deleting three points destroys at most three. Thus in a known set of induced-circuit words, form its difference histogram and keep only differences appearing at least five times. Test 4-spaces whose nonzero elements all survive, then test their cosets directly. This is a safe exact prefilter.

The [replay](../../03-artifacts/scripts/kaczynski_blue_affine_thirteen_cubic_census_20261211.js) enumerates connected simple cubic graphs with breadth-first discovery labels, merges graphs only after exact permutation-compatible adjacency matching, and reads induced circuits via fundamental cycle-space masks. The counts at sizes 8,10,12,14 are respectively 5,19,85,509 isomorphism classes, all negative. Sizes below 8 have cycle rank below five. Cubic size is even. This independently proves the 16-mark minimum in this stated model, not for hosts containing degree-two marks. A partial-chart witness at size 16, with zero-based edge order, is
```
E = [[0,1],[0,2],[0,3],[1,4],[1,5],[2,6],[2,7],[3,8],[3,9],[4,10],[4,11],[5,12],[5,13],[6,14],[6,15],[7,8],[7,9],[8,10],[9,14],[10,12],[11,13],[11,15],[12,15],[13,14]]
induced cycle masks = [2114603,2246310,2385165,2516864,4735531,4866214,5006093,5136768,9446443,9578150,9700621,9832320,16646528]
```
The other three words of that affine chart are connected but have chords (on original edges 10 or 14). Six host edges are not used by any of the thirteen queried circuits. Thus this witness realizes precisely the punctured chart, unlike the unpunctured diamond ring.
