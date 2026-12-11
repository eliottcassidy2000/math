# Two tree medians decide planarity after the double honeycomb switch

The [one-branch switch](https://github.com/eliottcassidy2000/math/blob/74b50111a1b5e321d9d08081e6379f818bcfc028/05-knowledge/results/gauss_honeycomb_branch_complement_tree_switch_20261211.md) reads the three arm lengths from a median in the empty tree. The [double switch](https://app.slack.com/archives/C0CR5PHT4LR/p1796994829745619) can give a toroidal K3,3. It need not: there is an exact (2,2,5) cell whose double switch is a **subdivided triangular prism**. The abstract output is planar, even though its inherited embedding still has three disk faces on the torus.

## The criterion for any marked tree

Let T be a finite tree. Attach new vertices A,B to distinct triples of ports P_A,P_B in T; the two triples may share ports. The resulting graph is nonplanar **exactly when** the triples have the same tree median x, and they lie one port each in the same three components of T−x. In particular neither triple may contain x in the nonplanar case. For the triangular-lattice double switch the tree has maximum degree three, so just check that the medians coincide and no port equals that median.

For sufficiency, consider each of the three shared components. The paths from x to the two corresponding ports coincide up to a last common site u_i; it may itself be one port. These common prefixes and the six remaining port branches, with the new edges to A,B, form a subdivision of K3,3, with sides {A,B,x} and {u_1,u_2,u_3}. The three prefixes are disjoint except at x, even when two corresponding ports coincide with each other.

For necessity, the full graph has cycle rank four, so a K5 subdivision (rank six) cannot occur. By Kuratowski, a nonplanar graph therefore contains a K3,3 subdivision. Each of A and B has to be a branch vertex in it: deleting either leaves a graph of rank two, whereas deleting a missing or internal degree-two vertex of such a subdivision would leave rank at least three. They must lie on the same side of K3,3, since removing two opposite-side branch vertices leaves the subdivided four-cycle on the other four, impossible inside T. Call the third same-side branch vertex x. Its three paths to the opposite side start in three different components of T−x, and in each of those components lie both ports serving the two edges to A and B. This is exactly the asserted median condition.

There is also a clean statement about the core. After pruning leaves and suppressing degree-two vertices, if the result is simple and cubic, then it has six vertices (by cycle rank four). The only simple cubic graphs of order six are K3,3 and the triangular prism: their complements are the two possible disjoint-cycle graphs of degree two, respectively two triangles and a hexagon. The rank condition alone cannot tell the two apart.

## A 15-site exact lattice witness for the prism

In the (1,ω) lattice, take actual global direction words

    05, 21, 43233.
    
The three endpoints are (2,−1), (−1,2), (−4,0), so periods (3,−3),(6,−1) have index 15. The quotient has eight occupied sites and nine prescribed links, with all unit neighbors accounted for. Since 15=2(2+2+5)−3, the triangle bound is exact.

Here is a compact replay of the complementary tree and its ports (coordinates are period classes). Label the empty vertices

    U=(0,1), W=(1,1), Y=(2,0), Z=(0,−2),
    X=(−2,1), V=(1,−1), J=(−1,0).

The entire tree is the chain U−W−Y−Z−X−V with one extra edge X−J. The old source A meets {U,V,J} on that tree, and the old target B meets {U,V,Y}. The medians are X and Y, which are distinct. After the double switch, suppress W,Z,J. The reduced graph has triangles (A,V,X) and (B,U,Y), joined by the three edges A−U, V−B, X−Y. Its actual toroidal face lengths are 6,6,12; these are not the face lengths of its planar prism embedding. The switch therefore retains topological information lost by abstract planarity.

For an arithmetic comparison to the K3,3 flow computation, the subdivided prism has **216 spanning trees** and cyclic critical group of order 216. A spanning tree consists of the six empty-tree edges plus A−U and B−Y. For the four omitted edges A−J, A−V, B−V, B−U oriented in that order, the fundamental-cycle Gram matrix is

    7   5   2   -2
    5   7   3   -2
    2   3   5   1
    -2   -2   1   4.

Its determinantal divisors are 1,1,1,216, giving the claim by [the integral flow-lattice description of the critical group](https://www.numdam.org/item/BSMF_1997__125_2_167_0/). The unit-edge checks are obtained directly by taking the three unit-direction words modulo the two periods; the two displayed port sets then determine every edge of the switched output.
