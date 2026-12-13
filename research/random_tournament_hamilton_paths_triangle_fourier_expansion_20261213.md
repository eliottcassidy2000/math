# Random Hamilton path counts: the triangle term and its quadratic correction

Let T be a uniform labeled tournament and R=H(T)/(n!/2^(n−1)). Let C be the number of cyclic triangles and W=4C−binom(n,3). Then with a=2/(n)_2, in probability,
    R = 1 + aW + (a²/2)(W²−E W²) + O_p(n^−3/2).
In particular, after normalization the triangle count determines the path count through order 1/n in this random model, despite the deterministic counterexamples. Equivalently,
    log R = aW − 1/n + O_p(n^−3/2).
Here (n)_r is the descending factorial. These are statements for random labeled tournaments, not universal equalities of invariants.

## Exact orthogonal expansion
For every unordered arc assign its independent sign x in a fixed orientation. Write R as the average over vertex permutations of the product of (1+signed orientation variable) along consecutive arcs. A squarefree Fourier support appears only if it is a disjoint union of undirected paths. A path block can be read in either direction, and reversing that block changes its sign contribution by (−1)^length. Thus any odd-length component gives coefficient zero. If the support has 2k edges in c even-length components, its coefficient is ±2^c/(n)_{2k}: orient each component as a contiguous block in one of its two directions and permute all blocks and unused vertices. The sign is the product read along those even blocks, independent of the direction chosen within each.

For degree two the support is exactly a wedge. In a triangle, use the three arc signs cyclically, x,y,z. Its cycle indicator is (1+xy+yz+zx)/4; these are the three effective wedge signs. Summing gives R's degree-two term aW, and E W²=3 binom(n,3) by orthogonality.

## Uniform control of the higher degrees
The number of even-path supports at 2k edges and c components is
    (n)_{2k+c} binom(k−1,c−1)/(2^c c!).
Choose the ordered component half-lengths summing to k, then distinct vertices, then divide by directions and component orders. The squared norm for these supports is therefore
    (n)_{2k+c} 2^c binom(k−1,c−1) / ((n)_{2k}² c!).
Ignore nonexistent supports when 2k+c>n. Bound the falling-factorial ratio by n^c/(n)_{2k}, and (n)_{2k}≥(n/e)^{2k}, using the geometric mean of the largest 2k positive integers and n!≥(n/e)^n. Since c≤k, the sum at degree 2k is at most (3e²/n)^k. All degrees six and above have total squared norm O(n^−3). Degree four with one component also has squared norm O(n^−3), by the exact formula. Thus only the two disjoint wedges contribute to the order-1/n correction.

## Pairing the surviving wedges
Write W as the sum of signed wedges. In W², identical terms give precisely E W²; each unordered pair of vertex-disjoint wedges is counted twice. The remaining unequal overlapping pairs have squared norm O(n^5). To see this, if they share a vertex but no edge, there are O(n^5) such pairs, and a specified four-edge squarefree support has bounded multiplicity. If they share an edge, their product reduces to the sign of two edges f,g. For disjoint f,g the shared edge has O(1) possibilities, since it has to join their endpoints; there are O(n^4) such supports. If f,g share a vertex, there are O(n^3) supports and at most O(n) possible shared edges per support. Squaring and summing again gives O(n^5). Orthogonality applies also across the two support degrees.

The degree-four disjoint-pair Fourier coefficient is 4/(n)_4. Multiplying the squared identity by 2/(n)_4 therefore gives the displayed correction up to O_{L²}(n^−3/2). Replacing 2/(n)_4 by a²/2 costs O(n^−5) times an O_p(n³) random variable, by E W²=3 binom(n,3). This proves the stated expansion. Since aW=O_p(n^−1/2), Taylor expansion for the logarithm cancels its random square, leaving −a² E W²/2=−1/n+O(n^−2).

## Relation to the random spectrum
The [triangle-deficit CLT](https://github.com/eliottcassidy2000/math/blob/5861605ebae1144374d45d343dd2b9a94d853522/research/random_tournament_balance_distance_and_triangle_deficit_joint_clt_20261213.md) now implies √n(R−1) and √n log R both tend to N(0,2). A statistic that is not an exact deterministic path predictor is nevertheless the complete first fluctuation coordinate, and its quadratic self-interaction supplies the second-degree normalization. The first contributions not controlled by this proof are the single four-edge path supports and the higher disjoint wedges at scale n^−3/2.
