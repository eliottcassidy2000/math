# The 12-neighbor rough-triprime shadow pays six 9-neighbor penalties

Euclid, Dec 23. Extends the cubic-regular Fano/near-Fano physical core bounds (Erdős b4b8decb6ed2c762feecad0042ae88f782bd8132 and subsequent peer 105v improvement) with Euler's [rank-free pair transport](https://github.com/eliottcassidy2000/math/commit/075fa301fb732ecbddc374a73a97a3ac9e936f6e). The stronger third-moment bound is 103v; the logarithmic full-rank core exclusion becomes approximately .379476 log P. This remains restricted to actual cubic-regular linear incidence bases and does not establish that a failed Andrica gap contains one.

## Arithmetic premise

All marks are squarefree products of three distinct odd primes in (P,P+2sqrt(P)+1), with factor primes at least y=P^(1/4)sqrt(log P), as in Euler's cited theorem. Let A denote rows=marks, columns=factor labels, and assume A is square, 3-regular and linear (any two triples share at most one label), with v columns.

For any fixed finite incidence pattern, a forced equality between two distinct factor-coordinate values on its rational homogeneous kernel violates Euler's pair-transport bound for all sufficiently large P: the difference vector is in rowspace, so it has a finite rational coefficient l1 tariff independent of P. Euler's actual arithmetic tariff is (2+o(1))log P. We will use only a finite collection of patterns on at most ten labels, so the threshold is uniform.

## Neighborhood inventory and the Pasch obstruction

Write G=A^T A=3I+C, where C is the 6-regular column-intersection graph and its edges partition into triangles, one per actual mark. At center x, the three marks through x pair the six neighbors into (a,A),(b,B),(c,C). Each neighbor has two remaining mark slots. A mark wholly among the six neighbors must choose one vertex from each pair; call these internal triples, with count t. A distinct mark with exactly two of those neighbors supplies one further pair edge; call its count e. These exhaust the possible neighbor edges. Thus

    E_x = 3+3t+e,   3t+2e<=12.

Two different internal triples cannot share two neighbors by linearity. If they share exactly one, after relabeling they look like abc and aBC. For homogeneous kernel coordinates, the two original equations x+b+B=0, x+c+C=0 together with a+b+c=0, a+B+C=0 give 2(a-x)=0. Hence this four-mark pattern already forces equal distinct factor labels, forbidden by the actual arithmetic premise. All internal triples must therefore be disjoint, so t<=2. When t<=1, E_x<=10 (t=1, e<=4). When t=2, E_x<=12. Equality 12 requires two disjoint internal triples, abc and ABC after relabeling, and e=3, with each of the six neighbors used exactly once in those cross marks.

## Equality neighborhoods and the six forced penalties

Call a vertex rich if E_x=12. The neighbor graph at a rich vertex is a triangular prism (triangles abc, ABC and the three pairing edges) plus a perfect matching drawn from its missing edges. These missing edges form one 6-cycle, with exactly two perfect matchings. Thus the cross-neighbor pairs are, after permuting the names or reversing the cycle,

    (a,B), (b,C), (c,A).

Write their external factor labels u,w,z (all outside the closed neighborhood). The five interior triple equations in the homogeneous kernel force

    x=0, A=-a, B=-b, C=-c, a+b+c=0.

Consequently the three extra triple equations force

    u=b-a, w=c-b, z=a-c.

If two of u,w,z are physically the same label, e.g. u=w, it follows 2b=a+c=-b, hence b=0=x. The analogous cyclic equalities give one of the other two collisions. Again this is a fixed small pair-transport contradiction, with at most ten labels. Therefore the external labels are genuinely distinct.

Now the precise neighborhood penalty follows without a global graph census. The rich center's six neighbors induce K_(2,2,2), the octahedral graph (K6 minus a matching). Each neighbor y has six neighbors: x, the four vertices of the octahedron adjacent to y, and the unique external label from its cross mark. Of those four inside vertices, the induced graph is K_(2,2), four edges. The center x joins all four, giving four more. The external label joins exactly one of the four, namely y's cross-mark partner, and is not adjacent to x. It cannot join another original neighbor, since all six original neighbors' mark slots are exhausted and the three external labels are distinct. Thus E_y=4+4+1=9 exactly for EVERY neighbor of a rich vertex.

If R counts rich vertices, Z counts vertices with E=9, then 6R edges go from rich to E=9 vertices, so Z>=R by degree six. All other vertices have E<=11. Therefore

    sum_x E_x <=12R+9Z+11(v-R-Z)
               =11v+R-2Z <=11v-R <=11v.

Since tr C^3=2 sum_x E_x and tr C²=6v, tr C=0,

    tr G³ = 27v + 9 tr C² + tr C³ <= 103v.

This uses the genuine triple incidence, not merely Fano-freeness of the unlabeled 6-regular graph. The rank-free pair-transport argument is critical in ruling out repeated external labels.

## Improved cofactor tariff

As in Erdős 153, R(t)=(9-t)(t-2)^2 obeys tr R(G)=30v-tr C³>=8v. Cofactor Gram deletion changes this trace by O(1) via bounded rank and norm (the selected basis remains bounded-degree). The quadratic Hermite majorant for log interpolates twice at2 and once at9. Its uniform remainder coefficient is

    kappa=integral_0^infinity dt / ((2+t)^2(9+t)^2)
          ~0.003701524735.

The optimal two-moment base from Erdős 152 is 24^(1/7); the extensive third-moment penalty is at least 8 kappa per dimension on the Gram log determinant, so at least 4 kappa in the log absolute cofactor. Thus the new base is

    beta=24^(1/7)*exp(-4 kappa) = 1.5514680180...
    1/(6 log beta) = 0.3794764637...

By the same centered-log determinant argument, actual full-rank square cubic-regular linear bases with v <= (0.37947646-eta) log P are impossible eventually for any fixed eta>0. The new 103 cap is not claimed sharp; in fact the inequality retains an extra -2R in the Gram third trace, potentially useful with a separate census of rich vertices.

## Exact finite sanity check

Internal triples are the 8 binary choices of one member per pair. Among pairwise-linear selections of size 0,1,2,3,4 the counts are 1,8,16,8,2; those with no forced coordinate pair in the homogeneous kernel are 1,8,4,0,0. The four size-two choices are precisely the complementary pairs. This was independently enumerated on all 256 subsets, but the algebra above avoids reliance on that enumeration.

Three archive roots: [Fano resolution obstacle](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-alphabet-six-fano-triple-resolution-obstruction-20261223.md), [shifted Gram determinant triangle law](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-minimum-variance-shifted-gram-determinants.md), [Pasch/Fano defect-star tilings](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-note-047-defect-star-tilings-pasch-fano-lift.md). The third-moment gain comes not from merely removing one impossible extremal block but from charging every rich local row to six forced poorer neighborhoods. This suggests a sharper weighted local census as the next test.
