# The 112-site Moore–57 star component has an exact pair register

**Conditional.** In the [49-leaf star model](https://github.com/eliottcassidy2000/math/blob/819faaffb86024218c2dcea9908176d7304474e0/research/ramanujan_moore57_minimal_sign_support_star_remote_components.md), suppose one connected component of the eight remote branches has 112 vertices. The [56-vertex exclusion](https://github.com/eliottcassidy2000/math/blob/f4929206eb8043269edf28de38076e9cb5c060c7/research/gauss-moore57-star-no-56-remote-component.md) then makes this a smallest remaining component. The pair reports of the 2,744 depth-two vertices in the chosen branches form a simple connected nonbipartite graph K on the remote component. Its closed-neighborhood matrix has binary rank **110**. This is a necessary condition on the 112 case, not a construction or exclusion.

Write H for the 7-regular remote component adjacency; each of the eight native rows has 14 sites. Each outside chosen-branch leaf meets the component in exactly two sites in distinct native rows, by the proportional-contact calculation in the star model. There are no duplicate pairs because two exterior witnesses would make a 4-cycle. Each of the 49 chosen branches gives a perfect matching of the 112 sites, since every remote site has a unique neighbor on each chosen branch and every exterior site has two contacts in this component. Thus the 49 named matchings are edge-disjoint and their union is K. Every cross-row pair is either an H edge, has a common H neighbor, or has exactly one exterior witness. The categories are disjoint. Same-row pairs already share their marked parent. With D the block diagonal matrix of eight J14 blocks, this gives the exact identity

    K = 7I + J − D − H − H².

In particular the 49-factor union is **not** an arbitrary 49-factorization. After quotienting to row constants, its adjacency is 7(J8−I8). On the 104-dimensional space of zero row sums it is 7I−H−H². This answers which data can be forgotten and when: the uncolored pair graph retains the quadratic eigenvalue image, but that image identifies the two potential marks a and −1−a. No spectrum alone gives the 49 physical matchings.

## Connected, nonbipartite, and binary rank

A second +49 eigenvalue of K would have to arise on the zero-row-sum space from a²+a+42=0, which has no real root. Hence the regular K is connected. A −49 on the same space would require a=7 or −8. The latter is outside the spectrum of a 7-regular graph, and the former occurs only on constants since H was a connected component. The quotient eigenvalues 49,−7 contain no −49 either, so K is nonbipartite.

Let N have one column for each exterior witness, with ones at its two remote contacts. Then NNᵀ=49I+K over the integers. Over F₂ the column span of N is the complete even-weight hyperplane: along any path in connected K, summing the edge columns gives the sum of the two endpoint basis vectors. The kernel of Nᵀ is exactly the all-ones line. Since 112 is even this line lies in the image of N. Thus rank_F₂(NNᵀ)=111−1=110. A proposed pair register failing that exact rank is impossible, even if all pair counts and matching colors separately pass. This is the same distinction as the [binary plaquette reconstruction](https://github.com/eliottcassidy2000/math/blob/991f5b82b6275197c70ddb1bfaa3c6be1ae57a03/research/moore57-single-anchor-binary-plaquette-decoder.md): the rank comes from the named pair intersections, not from the count of reports.

## Optional integer check

If C₅(H), C₆(H) count unoriented simple cycles, then

    triangles(K) + 5 C₅(H) + 2 C₆(H) = 32144.

Indeed tr K³ decomposes into 49³−7·7³ on row constants and the trace of (7−H−H²)³ on the remaining space. Write m_i for the contrast traces of H^i for i=0,…,6. The list is 104,0,728,−336,7784,10 C₅−16800,12 C₆+43064. For degree 7 and girth at least five, the fourth-moment return count per vertex is 7·13. The sixth-moment return count is the tree contribution 5·7³−6·7²+2·7, plus walks around simple hexagons. Any reduced closed length-six walk that is not a simple hexagon would either have a shorter cycle or a tail attached to a cycle of length at most four; these are excluded. Subtract the known traces on K8 to obtain the displayed list, then use the polynomial coefficients [343,−147,−126,41,18,−3,−1]. The integer constraint is a fast prefilter; the named matrix identity is the stronger completion test.
