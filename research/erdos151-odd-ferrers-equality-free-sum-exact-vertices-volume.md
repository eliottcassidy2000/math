# The odd Ferrers equality face is a free sum of two simplices

22 December 2026. A geometric refinement of the exact all-order tariff (4def38c4284a2e169c9217a4fe4198144eb50521) and the whole-weight equality theorem (34bd02406bd70c9b9dbc431030e68aa36fc141a1, adb56d565e3000ea118b7c6fc06a0fe80e2c8cb4).

For m=2n+1 rows let x_1,...,x_n be the minority magnitudes and y_1,...,y_(n+1) the majority magnitudes. The equality condition is
    sum x_i=sum y_j=1/2, x_i>=y_j>=0 for all i,j.
The additional inequalities comparing r largest x to r+1 smallest y are automatic: by complement they are equivalent to the sum of n-r smallest x being at least the sum of n-r largest y, which follows from x_i>=y_j. Call the entire optimal face P_n.

**Theorem.** For n>=2, P_n has dimension 2n-1, exactly 2n+1 vertices and n(n+1) facets. Its combinatorial type is the free sum of an n-simplex and an (n-1)-simplex. Its polar (after translating the balanced point to the origin) is the Cartesian product of those two simplex types. The facet labels are exactly the n by (n+1) minority-majority comparisons; the vertex labels are exactly the original 2n+1 marks. In particular n=2 (five rows) gives the genuine triangular bipyramid with five vertices and six triangular facets, dual to the triangular prism. There is no analogy assumption involved: these are the actual equality inequalities.

## Coordinate proof and decomposition

Put D=2n(n+1) and center at the balanced point:
    u_i=D(x_i-1/(2n)), v_j=D(y_j-1/(2(n+1))).
Then sum u=sum v=0, and x_i>=y_j iff v_j-u_i<=1. Nonnegativity of the original weights follows already from these inequalities: define s=-min_i u_i, r=max_j v_j; both are nonnegative, and s+r<=1. Since sum u=0, u_i>=-1 implies x_i>=1/(2(n+1))>0; sum v=0 and v_j<=1 imply v_j>=-n, hence y_j>=0.

In the orthogonal zero-sum coordinate spaces consider the two simplices
    U=conv{n e_i-1 : 1<=i<=n},
    V=conv{1-(n+1)e_j : 1<=j<=n+1}.
Their respective gauges are -min u_i and max v_j. Indeed for u with gauge s, lambda_i=(u_i+s)/n>=0, sum lambda=s, and u=sum lambda_i(n e_i-1); similarly mu_j=(r-v_j)/(n+1)>=0, sum mu=r, and v=sum mu_j(1-(n+1)e_j). Thus the face is exactly
    P_n (centered and scaled) = conv[(U,0) union (0,V)]
since the remaining weight 1-s-r can sit at the common origin. This is the free sum, and shows the full two-shore Cartesian comparison matrix is its facet incidence, not an imposed triangulation.

Its original-weight vertices have two types:

* A_j, n+1 choices: x_i=1/(2n) for all i; y_j=0, every other y=1/(2n). These are precisely deletion of one majority row.
* B_i, n choices: all y_j=1/[2(n+1)]; one x_i=1/(n+1), every other x=1/[2(n+1)]. These are precisely splitting the weight of one minority row into two equal rows in the symmetric even enlargement.

Each simplex contains the origin in its relative interior; linear functionals on its own coordinate space expose its vertices, so all listed vertices remain vertices of the free sum and there are no others. Each inequality u_i-v_j>=-1 supports a facet: its equality face contains n-1 vertices of U and n vertices of V, affinely independent and of total dimension 2n-2. Thus there are n(n+1) facets. More generally a proper face consists of a proper vertex subset of each simplex (either subset may be empty). Consequently
    f_q = C(2n+1,q+1)-C(n,q-n)-C(n+1,q+1-n), 0<=q<=2n-2,
with out-of-range binomials zero. The polar product gives the same count.

For n=1, the face is simply a line segment (x=.5; y_1+y_2=.5); U is a point at the origin, not an extra vertex.

## Exact volume fraction and physical consequences

Use the Euclidean measure in each affine zero-sum shore. The A simplex has side sqrt(2)/(2n), dimension n and volume sqrt(n+1)/[n!(2n)^n]. The B simplex has side sqrt(2)/(2(n+1)), dimension n-1 and volume sqrt(n)/[(n-1)!(2(n+1))^(n-1)]. Their spaces are orthogonal. For a free sum of two bodies containing the origin in dimensions p,q, its volume is p!q!/(p+q)! times the product of their volumes: integrate the second body's radius (1-r)^q over the first body's radial shell p r^(p-1)dr. Thus
    vol(P_n)=sqrt(n(n+1))/[(2n-1)!(2n)^n(2(n+1))^(n-1)].

The product of all nonnegative shore weights of mass 1/2 has volume
    sqrt(n(n+1))/[(n-1)! n! 2^(2n-1)].
Therefore the exact fraction of independently uniform simplex-distributed physical weight pairs attaining the sharp tariff is
    1/[binom(2n-1,n) n^n (n+1)^(n-1)].
For n=2 it is 1/36. The equality region is full-dimensional, yet its relative volume falls superexponentially. This is a useful distinction between generic physical weights and worst-case weights.

Every nonnegative assignment of equal total masses gives a normalized centered point, with exact gauge s+r=max v-min u. The one-number criterion is s+r<=1. If it exceeds 1, radial scaling by 1/(s+r) returns to the equality face while keeping both shore sums; this is a simple explicit correction, not a claim of optimal L1 repair.

This can be used when lifting the local tariff to actual weighted clique repair: optimizing weights need not be uniform. They are convex combinations of two physically meaningful operations (delete a majority row or duplicate/split one minority row), with all admissible mixtures known exactly. The global Erdős #151 clique-transversal gluing remains open.
