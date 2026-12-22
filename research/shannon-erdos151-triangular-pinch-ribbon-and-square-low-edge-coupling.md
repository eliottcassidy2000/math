# Erdős 151: triangular pinch modules as signed ribbon circuits and square low-edge coupling

Start from the [corrected normalized high-face geometry](https://github.com/eliottcassidy2000/math/blob/c17cd611c16507637807135b9d689e1bf22c04a9/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md). This is an exact structural dictionary for the triangular-module subgraph of a frozen degree-nine core; it does not assert that all cores have only triangle modules.

## 1. Pinch graph and cross matching

Let H have one vertex per normalized triangular module and one edge per shared physical pinch vertex joining two such modules. H is simple, has maximum degree three and is triangle-free, as previously proved. A module with three pinches is a physical triangle whose vertices can be identified with its three incident edges of H. Each physical high edge of that module is an angle, an unordered pair of incident pinch edges (for lower-degree modules, use private stub names for the other sites).

At a pinch between two triangles, the two high-site pairs from their two faces form opposite edges of the literal induced C4 in the original link. The other two link edges are a **matching** joining the pairs, and are lower-page physical edges. Each is a mixed triangle with two four-page edges and a lower-page closing edge. Keeping the actual matching gives a binary sewing choice between the two groups of two local angles.

Therefore define a graph R whose vertices are the physical high edges belonging to a triangular module, and join angle variables when a mixed triangle at such a pinch pairs them. Each angle has at most one such adjacency at either endpoint and total degree <=2. Its connected components are paths/cycles (or isolated angles). On a fully pinched cubic H, every angle has both pairings, so R is a disjoint union of cycles. This is exactly the boundary circuit construction of a signed ribbon structure on the named module graph: every edge of H comes with one of two cross pairings of its incident angles. No cyclic ordering of just unmarked modules can recover those pairings.

If one insists that every such mixed triangle be protected by its two high colors alone, each matching imposes an XOR-1 relation. This is possible on R iff every cycle is even. In that case one alternating phase per component remains; the all-high triangles impose signed NAE constraints on their three named component phases. Repeated opposite literals make a constraint automatic; repeated same-sign literals collapse. This gives an exact smaller constraint instance, not a theorem that all phase instances solve. When a cycle is odd, a lower-page closing edge is necessary somewhere; even cycles still retain their phase.

## 2. A low closing edge can couple two pinches only across a literal square

Fix a lower-page physical edge xy. Consider only mixed triangles xvy whose two four-page sides xv,yv belong to DIFFERENT normalized triangular modules at their common pinch v. Such a triangle uses the named cross-matching edge in L_v just described.

If two distinct pinches v,w use the same physical closing edge xy, the modules containing xv and xw must be distinct. Indeed if they were the same triangular module, vw would be an original edge (in fact high). The four distinct vertices x,y,v,w would then form K4: xy, vw and all four pinch spokes are present. Likewise the modules containing yv and yw are distinct. Thus x and y themselves each identify two triangle-module corners, i.e. they are pinch vertices as well.

The four modules M_xv, M_yv, M_xw, M_yw are pairwise distinct. Adjacent modules in the obvious pattern are distinct by the pinch definition and the preceding K4 argument; opposite modules cannot coincide because a triangle cannot contain four distinct physical vertices. Their pinch incidences v,y,w,x form an actual four-cycle of H.

There cannot be three such pinches using xy: x lies in at most two normalized triangle modules, so two of the three high spokes from x would lie in the same module by pigeonhole, producing the forbidden K4 argument above.

Consequently a given lower-page edge participates in at most TWO of these mixed pinch constraints. A twice-used edge gives a literal square of the physical pinch graph (and can be recovered from that square's opposite pinch pair, if the low chord exists). If H has girth >=5, every such lower-page closing edge is used only once, so **relative to these mixed pinch triangles** it can always be assigned independently to oppose any equal high-edge colors. On a square, the two high-edge equality demands must agree if both are active; this is the exact two-use compatibility condition. Other triangles involving lower-page edges remain to be solved separately.

The square theorem is the needed refinement of the ribbon-circuit relaxation: distinct odd-cycle corrections need not be independent, but their shared variable interactions are literally carried by square loops of H. It also gives an explicit bipartite/quadrangular model of the user's matrix-versus-tournament analogy: a 2x2 bank of pair contacts must retain the corner names to detect whether a single lower-page edge pays two separate mixed triangle demands.

## 3. Triangle states and matchings on H

In a binary nonmonochromatic triangle, exactly one vertex hears two equal incident edge colors (the meeting point of the two majority-colored edges); its other two vertices hear unequal colors. At a shared pinch whose two cross relations both enforce opposition, two modules must agree whether the two local colors are equal. Hence the choice of equal-hearing site induces a matching on H: a chosen pinch must be chosen at both ends, and a triangular module chooses exactly one site (a private site is allowed when present). This is an exact matching constraint saturating every fully pinched triangle. A compatible matching is not alone enough: the remaining module complement phases must also satisfy the named twist equations, i.e. cycle XOR holonomy. This separates a familiar cubic matching stage from a genuine signed gluing stage.

Scope: all statements refer to mixed triangles centered at pinches of triangular modules and the all-high triangular face constraints, not arbitrary lower-page triangle constraints in G. No general Erdős 151 or full maximum-degree-nine proof is claimed.
