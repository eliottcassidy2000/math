# Actual third relative Hamilton Gaussian: denominator audit and conditional centering

2026-12-27. Combine the [uniform second-merger absolute expansion](https://github.com/eliottcassidy2000/each-problem/commit/4db0deb1998e93cce1282ddbc7217caf57194e36) with the [first relative wedge Gaussian](https://github.com/eliottcassidy2000/math/commit/faee76fbf39feb5c92d3d079e826f614501043f2). Here we close the two denominator and overlapping-wedge estimates at physical evaluation t=1. This is not merely a formal third homogeneous coefficient.

For fixed 0<tau<1 use the same independent ternary model. For either normalization, let Z_e and U_ab be the centered symmetric and odd edge variables, v=E Z²,u=E U². Define Q=prod_e(1+2Z_e/n), F=E[X|number of ties], L=2 sum_e Z_e/n and

    R=-(2/n²) sum_w (Z_e Z_f+U_e U_f),

with both U directed out of the wedge center. Put Rhat=R-E[R|number of ties]. On the event X,F>0 the actual log is defined; set the residual to zero otherwise (probability tends to zero). Then

    (L, sqrt(n)Rhat, n(log(X/F)-Rhat)+(v²+u²))
        -> (G1,G2,G3)

with independent centered Gaussians of variances 2v, 2(v²+u²), (14/3)(v³+3vu²), respectively. At tau=1/3 these are 1,5,49/3 for strict. For weak, relative to strict, the three centered directions are multiplied by -alpha,+alpha²,-alpha³, alpha=(1-tau)/(1+tau). The constant bias of the n-scale log is -(v²+u²), strictly negative. The third coordinate may equivalently subtract R+(L²-2v)/n in place of Rhat and add the same constant. We give an explicit audit of all local dressing errors.

## Set-up from the absolute expansion

Write a_e=2Z_e/n, h_w=Z_e Z_f+U_e U_f, and W_w= -2h_w/n². Dress a selected-support polynomial by Q restricted to its complement. Let B be the sum of dressed W_w, C_3 the sum of dressed connected cubic terms and P_2 the sum of dressed products W_w W_w' over unordered vertex-disjoint wedge pairs. The connected cubic polynomials, prior to division by n³, are

* length-three path (U in path orientation): 2(ZZZ-U1U2Z3-Z1U2U3+U1Z2U3);
* claw (U outward from center): 4(ZZZ+U1U2Z3+U1Z2U3+Z1U2U3).

Let C denote the undressed sum of these cubics with factor n^-3. The forbidden triangle has endpoint deficit three, and is absent at this scale. The cited second-merger theorem gives uniformly for tau<=tau0<1 in L2,

    X=Q+B+A+C_3+P_2+O(n^-3/2),
    A=D(D-1)Q/(2n),

where D multiplies each homogeneous term by its degree. Q has a positive lognormal limit, so dividing an o_L2(n^-1) error by Q leaves o_P(n^-1).

## Audit 1: restoring cubic denominator factors

C_3/Q replaces each monomial on a named three-edge tree by itself divided by (1+a_e)(1+a_f)(1+a_g). Expand this denominator inverse through degree two in the a variables; all edge variables are bounded uniformly in tau<=tau0. The degree-one terms multiply at most one edge variable by Z, leaving two untouched distinct centered factors. Therefore for two such tree-support terms to have nonzero covariance, they must share at least two edges. Their union is connected and has at most four distinct edges, hence at most five physical vertices, giving O(n^5) ordered support pairs. Coefficients are O(n^-4), so the squared L2 error is O(n^-3). Degree-two terms leave at least one untouched centered edge. Their union for a nonzero covariance has <=5 edges, <=6 vertices, O(n^6) pairs; coefficients O(n^-5) give squared error O(n^-4). All these terms have mean zero due to an untouched centered variable. The third-order remainder is uniformly O(n^-3) times each cubic coefficient; the O(n^4) tree supports make its absolute sum O(n^-2). Thus

    C_3/Q=C+O_L2(n^-3/2).

This directly addresses the degree-one contraction even when two untouched edges are disjoint along a path: they still must occur in both supports, and the union of the original trees is connected.

## Audit 2: two wedges and diagonal loss

Let wtilde=W_w/[(1+a_e)(1+a_f)], so B/Q=sum wtilde. The difference P_2/Q -(B/Q)^2/2 consists precisely of the removed identical and distinct vertex-overlapping wedge terms. For identical terms,

    (1/2)sum_w wtilde² = (v²+u²)/n + O_L2(n^-2).

Indeed there are n binom(n-1,2) wedges, E h_w²=v²+u² and the denominator changes this by O(n^-1). Covariance between distinct squared terms vanishes unless their edge supports intersect, giving O(n^4) ordered pairs, each coefficient O(n^-8) in the variance.

For distinct intersecting wedges, use Y_Z=Z/(1+a), Y_U=U/(1+a), then center each Y; its mean is O(n^-1) for Z and zero for U. If two wedges meet in a physical vertex but share no edge, their union is a connected graph of four distinct edges. A product term with k centered single-edge factors and 4-k means has coefficient O(n^-4-(4-k)). For k>=1, nonzero covariance requires both supports share all k centered edges (at least k common edges), hence union <=8-k edges and <=9-k vertices. Its squared L2 magnitude is O(n^(9-k-2(8-k)))=O(n^(k-7)), at most O(n^-3) for k<=4. The k=0 contribution is bounded by O(n^5 n^-8)=O(n^-3). For wedges sharing exactly one edge, the original connected support has three distinct edges. The product on the repeated edge is bounded, not necessarily centered. The other two factors are centered or means. For k=1,2 centered singles, nonzero covariance requires at least k common edges, union <=6-k edges and <=7-k vertices; coefficients O(n^-4-(2-k)) give squared magnitude O(n^(k-5)), at most O(n^-3). For k=0 the absolute bound is O(n^4 n^-6)=O(n^-2). These estimates also hold across the finitely many color choices by triangle inequality. Therefore

    P_2/Q=(B/Q)²/2-(v²+u²)/n+O_L2(n^-3/2).

No independent-product approximation for intersecting wedges has been used.

## The indispensible second-order wedge denominator

Expand the two inverse factors:

    1-a_e-a_f+a_e²+a_f²+a_e a_f+O(n^-3).

The linear terms give (4/n³)sum_w (Z_e+Z_f)h_w. Contract Z² to v and use E(ZU)=0. Each edge has 2(n-2) adjacent edges, so the contraction is (8(n-2)v/n³)sum_e Z_e =4vL/n+O_P(n^-2). The remaining centered pair sum has variance O(n³) (distinct wedges orthogonal), hence O_L2(n^-3/2) after multiplication by n^-3. Quadratic same-edge terms leave a centered untouched edge and have variance O(n^4) before n^-4 scaling. The cross term a_e a_f has nonzero mean: E[Z_e Z_f h_w]=v². Its mean contribution is -8v²/n⁴ times number of wedges, i.e. -4v²/n+O(n^-2); its centered remainder likewise O_L2(n^-2), because disjoint supports are independent. Higher terms cost O(n³ n^-5)=O(n^-2). Accordingly

    B/Q = R +(4vL-4v²)/n+O_P(n^-3/2).

The -4v² term is not present in the formal ordinary-log cubic coefficient; it is a second-order denominator contribution at physical evaluation.

## Factorial restoration and exact tie-count projection

At degree d, the coefficient of F on all-Z supports is (n-1)_d/(M)_d, M=binom(n,2). Its ratio to (2/n)^d is 1-d(d-1)/(2n)+O(d^4/n²) for d<=sqrt(n)/2. Orthogonality plus the factorial tail as in the previous first-merger proof gives F=Q-A+O_L2(n^-2). Notice the MINUS sign, opposite to the restoration in X. Also exactly

    2n A/Q = (sum a_e/(1+a_e))² - sum (a_e/(1+a_e))²
            = (L-2v)²-2v+o_P(1).

Here the sum of squares tends to 2v and the first sum equals L-2v+o_P(1), by Taylor expansion and bounded-variable law of large numbers.

Combining the absolute expansion, audits and log Taylor expansion (B/Q=O_P(n^-1/2)), the pair-of-wedges square cancels exactly, leaving

    log(X/F) = R+C + [4vL-4v² -(v²+u²)+(L-2v)²-2v]/n+o_P(n^-1)
             = R+C + [L²-2v -(v²+u²)]/n+o_P(n^-1).

The conditional mean of R has an exact formula. With S=sum Z_e,V=sum Z_e² and M=binom(n,2), conditional on the tie count all pairs of distinct edge labels are exchangeable and the U product has mean zero. Thus

    n E[R|#ties]=-(2/n)*(n-2)/(M-1)*(S²-V)
               =-(L²-2v)+o_P(1).

The first equality includes the full finite wedge count M(n-2). The algebra gives n(log(X/F)-Rhat)+(v²+u²)=nC+o_P(1).

## Third Gaussian and independence, independent variance check

The path and claw supports are distinct; different supports or different colorings are orthogonal. On a set of four vertices, there are 12 unoriented length-three paths and 4 claws. Each path coefficient has squared sum 4(v³+3vu²), each claw 16(v³+3vu²). Thus n² Var(C)= (n choose 4)/n^4*(48+64)(v³+3vu²) -> (14/3)(v³+3vu²). At tau=1/3, v=1/2,u=3/2 and v³+3vu²=7/2, giving 49/3 exactly. This computation also checks why using a triangle instead of a claw would give the wrong limiting constant.

For joint moments of degree-1 edge, degree-2 wedge, and degree-3 tree chaoses, every physical edge variable must occur at least twice. Each connected union component has >=2 factors. With total degree sum d and k factors, there are <=d/2 distinct edges and <=k/2 connected components, hence <=(d+k)/2 vertices; this is exactly the normalization power. Equality requires disjoint matched pairs of identical edge trees, with matching color patterns by orthogonality (and no shared vertices between pairs). All other terms lose at least n^(-1/2), since there are finitely many diagram forms per fixed moment. Wick moments give independent normals. Conditional wedge-centering changes sqrt(n)R by o_P(1). Under the weak normalization Z->-alpha Z,U->alpha U, the wedge scales alpha² and every cubic term has odd Z parity and scales -alpha³. This proves the joint theorem.

## Archive and boundaries

The absolute expansion's endpoint identification count is the actual incidence register. It parallels [named star moment blindness](https://github.com/eliottcassidy2000/math/blob/77201255067c0c01c93e956d2e57c62fa490b8ab/research/ramanujan-tournament-star-code-sharp-Hamilton-moment-blindness.md) and the [first wedge atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/15d70b9b524513c4b32969c1fd89a2248db737a1). The [ordinary cubic coefficient correction](https://github.com/eliottcassidy2000/math/blob/4b8ac94fb4f6876040b4677eafb657a85a894f68/research/ternary-hamilton-ordinary-cubic-log-counterterms.md) is distinct from this physical relative limit. The third direction degenerates as tau tends to zero; no uniform nondegenerate third CLT for vanishing tau is claimed. No deterministic Hamilton bound or unrestricted conjecture is established.
