# Erdős #600: a constant-fraction insertion gain on progression cubes

In the diameter-two ternary progression cube G_k on 3^(k+1) vertices and 3·6^k edges, for every k≥2 **at least (5/27)e(G_k) edges can be added** on the same vertices, with cap two and no deletions. Every new edge is cross-part. If only one pair of parts may receive edges, the exact optimum is smaller: e(G_k)/6. This upgrades the [n/3 matching repair](https://github.com/eliottcassidy2000/math/blob/7ed0d77b59bef1f653d7727762ea86b551cfffee/research/erdos600_diameter_two_progression_cube_page_reservoir_20261214.md). It does not determine the full insertion optimum or the asymptotic extremal gap in [Erdős #600](https://www.erdosproblems.com/600).

The [quadratic-norm progression lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md) separates repairs by vertical fibers. Here the separation is different: one edit on a two-coordinate factor changes many cross-fiber adjacencies, and the number of pages is controlled by a product.

## Exact optimum for a single pair of parts

Use the notation (A_x,B_(x+t),C_(x+2t)) for old triangles, with t∈{0,1}^k. A missing A–B edge can only be inserted if it has exactly two old common neighbors: all nonedges have at least two and cap two disallows more. It consumes two old A–C edges and two old B–C edges, each with capacity for only one new page. Since there are 6^k old A–C edges, at most 6^k/2 such inserts are possible.

Fix one coordinate j. Insert every A_x B_(x+d) with d_j=2 and d_i∈{0,1} elsewhere. There are 3^k·2^(k−1)=6^k/2 of them. Its old common C neighbors come from solutions d=−t−u with t,u∈{0,1}^k; off j the two labels agree and are determined by d, while at j they are complementary. Thus for a fixed A vertex the consumed A–C edges are disjoint pairs indexed by the off-j binary word. For a fixed B vertex the corresponding B–C edges are also disjoint pairs with that index; the A endpoint is determined by B and d. No triangle can have two new edges because all new edges join the same pair of parts in an otherwise tripartite graph. Hence we attain the upper bound. Rotation of the parts (using the cyclic shift presentation) gives the same result for either other pair.

## A two-coordinate certificate and its lift

Label G₂ by 0…8, 9…17, 18…26 in parts A, B, C, each with the little-endian base-three address a+3b for (a,b). Add these 20 edges:

    (6,11) (3,14) (0,23) (17,21) (15,22)
    (8,16) (1,26) (1,20) (2,22) (0,15)
    (0,21) (17,23) (16,24) (4,10) (2,17)
    (16,18) (7,13) (1,9)  (5,16)  (1,12)

This gives a tripartite cap-two graph on the same 27 labels with 128 edges. The following compact certifier rebuilds the old 108 edges and checks every edge's codegree:

~~~python
from itertools import product

F = [(6,11),(3,14),(0,23),(17,21),(15,22),
     (8,16),(1,26),(1,20),(2,22),(0,15),
     (0,21),(17,23),(16,24),(4,10),(2,17),
     (16,18),(7,13),(1,9),(5,16),(1,12)]
G = [set() for _ in range(27)]
def edge(x,y):
    assert x//9!=y//9 and y not in G[x]
    G[x].add(y)
    G[y].add(x)
E = set()
for a,b,t,u in product(range(3),range(3),range(2),range(2)):
    x = a+3*b
    y = 9+(a+t)%3+3*((b+u)%3)
    z = 18+(a+2*t)%3+3*((b+2*u)%3)
    E.update(((x,y),(x,z),(y,z)))
assert len(E)==108
for x,y in E: edge(x,y)
for x,y in F: edge(x,y)
assert sum(map(len,G))==256
assert all(len(G[x]&G[y]) in (1,2) for x in range(27) for y in G[x])
~~~

For any tripartite graphs K,R with named parts, take their part-respecting direct product: pair vertices in the same named part, and join two vertices iff both coordinate pairs are edges. Every edge lies in triangles from the third part only, and its common neighbors form the Cartesian product of the two common-neighbor sets. Thus if K has cap two and R has cap one, their product has cap two. An insertion-only augmentation of K lifts without deleting any old edge. All three part-pair edge counts of R equal its triangle count, because each edge lies in exactly one triangle. It follows that adding m₀ edges in K adds exactly m₀ times that triangle count in the product.

Now G_k is the part-respecting product G₂ × G_(k−2), by splitting coordinates (G₀ is one triangle). The augmented G₂ therefore adds 20·6^(k−2) edges in G_k, giving the fraction 5/27. Direct checks at k=2,3,4 give 108→128, 648→768 and 3888→4608 edges. An easy ceiling for any insertion-only augmentation on these cubes is e(G_k)/4, because every new edge consumes at least four old-edge page slots. The example does not close the difference between 5/27 and 1/4.

The [product page-budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/93dd4f5e4e78ac37b8188b0017f076283cec2313/abstract-concepts/direct-product-page-budget-thinned-fiber-repair.md) already separates factor replacement from local fiber thinnings. The new transfer is that the projection must preserve **part labels** for this tripartite certificate, and all its changes can be insertions. Replacing arbitrary unmarked local pieces does not inherit the product of page counts.
