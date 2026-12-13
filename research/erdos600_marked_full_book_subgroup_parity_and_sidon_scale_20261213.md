# Marked and full tournament books separate by a forced mixed contribution

Work in [Hardy's marked three-part model for Erdős #600](https://github.com/eliottcassidy2000/math/commit/972b92a79c3bf312393a3b26427654f0705773d6). Let G be an odd abelian group of order m, S=-S a proper subset containing 0, s=|S|, and c(x)=1_S*1_S(x). On three copies of G orient the differences outside S forward around the three parts and those in S backward. Complete the comparisons within each part arbitrarily. A kept arc is a forward cross arc. Its *marked* cyclic triangle count (requiring all three parts) is m-2s+c(x) for difference x. This is the graph book for the #600 chart. The full tournament count also includes triangles with two vertices in a part.

## Every completion has exactly the same total mixed contribution

Fix an unordered same-part pair x,z. For a third vertex in the next part, the two possible orientations of the same-part edge select opposite differences of the missing neighborhoods x+S,z+S. Those differences have equal sizes, both s-c(z-x), because the neighborhoods have size s and symmetry identifies their intersection count with c. A third vertex in the preceding part gives the same count. Thus the number of mixed directed triangles through this pair is independent of its orientation.

Sum over the three parts and all unordered pairs. Since c(0)=s and sum_x c(x)=s^2, there are exactly

    3 m s (m-s)

mixed triangles. Each contributes to exactly one kept arc; its other cross arc is backward. Dividing by the 3m(m-s) kept arcs gives an average of **exactly s extra pages** in *every* completion. Consequently the unmarked maximum cyclic book over kept arcs is at least

    ceil(m-s + sum_(x outside S)c(x)/(m-s)).

This explains why an unmarked tournament read cannot simply substitute for the graph book, even in a model with enough symmetry to compute every marked page.

## Sharp optimal completion when the missing mask is a subgroup

If S is a proper subgroup, the smallest achievable maximum full book **over kept arcs** is exactly m-s+1, whereas the marked maximum is m-2s. Here s is odd, and the preceding lower bound needs a genuine parity repair by one.

Suppose the full maximum were at most m-s. The average is m-s, so every kept arc must have exactly s mixed pages. Fix distinct cosets X,Y of S and a part j, with parts indexed modulo 3. For an arc x in X_j -> y in Y_(j+1), the mixed pages are counted by A_j(x)+B_(j+1)(y), where A_j(x) counts incoming comparisons from Y_j to x and B_j(y) counts outgoing comparisons from y to X_j. Thus A_j and B_(j+1) must be constant on their cosets. Counting the orientations Y_j -> X_j in two ways gives constants A_j=B_j=a_j. The three equations a_j+a_(j+1)=s imply a_j=s/2, impossible for odd s.

For sharpness choose, for each unordered pair of cosets, a bipartite orientation with every row and column in one orientation having t=(s-1)/2 ones, and use the same choices in all three parts. Such a matrix is made from t cyclic perfect matchings under any labelling of the cosets. In the reverse direction each row and column has s-t ones. Every kept arc consequently has either 2t or 2(s-t) mixed pages, so the full maximum is m-2s+s+1 as claimed. Within a single coset the orientations are irrelevant. No claim is made about the maximum over internal or backward arcs, or beyond this #600 construction.

## Prime masks: excess two survives to square-root size, and no further in scale

For G=F_p in the dense chart s<p/2, Pollard's [representation theorem](https://doi.org/10.1112/jlms/s2-8.3.460) gives

    sum_(x outside S)c(x) >= t(2s-t)-ts = t(s-t),

by truncating at t=floor(s/2) and bounding contributions from inside S by ts. Thus H=max_(outside)c obeys H(p-s)>=floor(s^2/4), and s=O(sqrt(p)) whenever H<=2.

This scale is attained uniformly, not just at isolated sizes. For any k>=2 with p>32k^2+4 choose an odd prime q>=k and q<2k (for k=2 take q=3). The integers a_i=2qi+(i^2 mod q), 0<=i<k, have unique unordered sums: equality first forces the two index sums (the low digits are below 2q), then the two index square sums mod q, hence the same two roots mod q. In particular their nonzero ordered differences are unique. Let L=a_(k-1); translate these k integers by L+1 to get A in [L+1,2L+1], and use S={0} union A union -A in F_p.

The three sum bands A+A, -(A+A), A-A are disjoint as integers and do not alias modulo p, since p>8L+4. The only repeated difference in the middle band is zero, which is inside S. Pairs with a zero summand also land inside S. Thus every outside sum has at most two representations. Hardy's H<=1 classification excludes that case at this size in a prime group, so H=2. A replay checked 5,616 instances of this construction with p<6,000.

Both results are exact additions to the marked model. They do not settle the original fixed-book-cap problem below Mantel.
