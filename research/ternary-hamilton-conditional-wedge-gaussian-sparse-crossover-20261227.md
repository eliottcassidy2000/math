# The second Gaussian of strict and weak ternary Hamilton paths

2026-12-27. This completes the residual question after the [first tie-count lognormal theorem](https://github.com/eliottcassidy2000/each-problem/commit/3edaced1b4a3c58a880363cba43c62460c83e514), including the sparse-tie crossover. The earlier source is [March 22 S20bc](https://github.com/eliottcassidy2000/math/commit/df5ae1208c752eded9348b39ec24dc8c25bf20b1). Method: [named star support](https://github.com/eliottcassidy2000/math/blob/77201255067c0c01c93e956d2e57c62fa490b8ab/research/ramanujan-tournament-star-code-sharp-Hamilton-moment-blindness.md) and [deletion-Gram sidecar](https://github.com/eliottcassidy2000/math/blob/77201255067c0c01c93e956d2e57c62fa490b8ab/07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md). The projection method is related to the random-graph work of [Janson (1994)](https://doi.org/10.1017/S0963548300001012); this is a direct proof for the stated ternary model, no claim of literature priority.

## Statements

Each unordered pair is independently tied with probability tau, otherwise oriented uniformly. Write X_s,X_w for the strict and weak Hamilton counts divided by their respective means n![(1∓tau)/2]^(n-1). Let F_i=E[X_i|number of ties]. For fixed 0<tau<1, define

    alpha=(1-tau)/(1+tau), v=tau/(1-tau), u=1/(1-tau),
    sigma=sqrt(2v), eta=sqrt(2(v²+u²)).

There exist independent standard normal G,H such that jointly, in distribution,

    (F_s,F_w, sqrt(n)(X_s/F_s-1), sqrt(n)(X_w/F_w-1))
     -> (exp(sigma G-v), exp(-alpha sigma G-alpha²v), eta H, alpha² eta H).

Ratios may be set to zero where F_i=0, an event of vanishing probability. Uniform ternary gives sigma=1, eta=sqrt(5), alpha=1/2. Thus the second Gaussian is common to strict and weak, has the SAME sign, and is independent of the first, opposite-sign tie-count Gaussian. In particular the relative residual covariance is (5,5/16,5/4) in strict variance, weak variance, cross order.

For tau=tau_n->0, the following crossover holds:
- If n tau_n -> lambda in [0,infinity), then sqrt(n)(X_s-1,X_w-1) converges to (sqrt(2lambda)G+sqrt(2)H, -sqrt(2lambda)G+sqrt(2)H), G,H independent. At lambda=0 this is exactly the common binary wedge limit.
- If n tau_n -> infinity, the leading fluctuations divided by sqrt(tau_n) converge to (sqrt(2)G,-sqrt(2)G); the relative residuals multiplied by sqrt(n) still converge jointly to (sqrt(2)H,sqrt(2)H), independently.

## The two named edge coordinates

Let T_e denote a tie indicator; independent fair orientation signs epsilon_ab=-epsilon_ba are defined even on tied edges. Put

    Z_s,e=(tau-T_e)/(1-tau), U_s,ab=epsilon_ab(1-T_e)/(1-tau),
    Z_w,e=-alpha Z_s,e, U_w,ab=alpha U_s,ab.

Normalized arc indicator along ab is 1+Z_i,e+U_i,ab. These coordinates are centered and orthogonal on each edge, independent across distinct edges; strict variances are v,u. On an unordered wedge (center b, endpoints a,c), use the symmetric/antisymmetric product

    R_i=-(2/n²) sum_{b; a<c, a,c!=b} (Z_i,ab Z_i,bc + U_i,ba U_i,bc).
    Q_i=product_e (1+2Z_i,e/n).

Then R_w=alpha²R_s exactly. The key expansion (uniform for 0<=tau<=tau0<1) is

    X_i = Q_i + B_i + O_L2(n^-1),
    B_i/Q_i = R_i + O_L2(n^-1),
    F_i = Q_i + O_L2(n^-1),

where B_i is the same wedge sum as R_i, but each summand is multiplied by product_{e outside that wedge}(1+2Z_i,e/n). This is a first-order relative expansion; no assertion that X_i-Q_i itself is Gaussian without the lognormal factor.

## Proof of the expansion

Expand X_i over edge supports E of d distinct unordered edges and color each selected edge Z or U (using a fixed orientation for U). Different edge-colored monomials are orthogonal in L2, including when two colors differ on the same edge. Nonzero coefficients require E be a linear forest. If it has r connected components, the coefficient has absolute value 2^r/(n)_d when every component has even U parity, zero otherwise: contract each component to a block and choose its traversal direction, summing over reversals. The sign is the product of the fixed-orientation comparisons. This is exact. All-Z matching coefficients of X_i are 2^d/(n)_d, whereas Q_i contributes (2/n)^d to every all-Z support.

For a support consisting of one two-edge wedge and d-2 separate edges, r=d-1. The allowed colorings are all Z, or both wedge edges U with all singleton edges Z. At the center the same-outward U product is NEGATIVE of the oriented traversing product. The all-Z coefficient from Q_i+B_i is 2^d/n^d-2^(d-1)/n^d=2^(d-1)/n^d; the UU coloring has precisely the opposite center sign and same absolute coefficient. B_i contributes nothing to matching supports. So on every support with at most one incidence collision the difference X_i-Q_i-B_i has coefficients bounded by O(d²/n)*(2/n)^d for d<=sqrt(n)/2, using n^d/(n)_d=1+O(d²/n). Its squared L2 mass is O(n^-2) after summing over supports and colors: there are at most binom(M,d)2^d monomials, M=binom(n,2), with squared norms bounded by C^d uniformly in tau<=tau0.

Every other support has at least two distinct adjacent pairs of selected edges. The fraction of d-subsets with such a pair of incidences is O(d^4/n²): union bound over pairs of edge indices, sampling the next adjacent edge from at most 2n neighbors out of M-O(d) available. This holds also if the two adjacent pairs share an edge (condition on it first). For d<=sqrt(n)/2 the coefficients of X_i,Q_i are O((2/n)^d), and those of B_i are O(d²(2/n)^d), since there are at most binom(d,2) choices of its wedge. Hence their total squared mass on these supports is bounded by n^-2 times a summable series O(sum_d d^8 C'^d/d!). For d>sqrt(n)/2, Q_i,B_i have factorial tails by the same coefficient bound. X_i has an independent all-degree factorial tail from the exact [two-path run formula](https://github.com/eliottcassidy2000/each-problem/commit/3edaced1b4a3c58a880363cba43c62460c83e514): its degree-d squared norm is at most (2C'')^d/d!, since each fixed d-subset of a path has overlap probability <=2^d/(n)_d and its centered factors have covariance bounded by (C'')^d. This is superpolynomially small above sqrt(n)/2. Thus the first expansion holds uniformly.

For the second expansion, divide by Q_i (positive for n large). The two included edge factors in each wedge denominator may be expanded uniformly as 1-2(Z_e+Z_f)/n+O(n^-2). The O(n^-2) remainder multiplied by the wedge coefficient and summed over O(n³) wedges is O(n^-1). The linear correction is n^-3 times a sum of bounded centered two-edge functions: each summand has zero mean by edge independence and centered Z,U. Two summands on disjoint edge supports have zero covariance. The number of ordered wedge pairs sharing an edge is O(n^4), so the sum has L2 norm O(n²). This too gives O_L2(n^-1).

Finally conditioning on the tie count first eliminates all nonempty U coordinates, since the independent orientation signs have mean zero, then symmetrizes edge labels. Each all-Z coefficient of degree d in F_i is binom(n-1,d)/binom(M,d): given the global tie count, sampling the n-1 edges of a fixed Hamilton path is hypergeometric, regardless of its path shape. Compared to (2/n)^d, the ratio is product_{j=0}^{d-1}(1-j/(n-1))/(1-j/M)=1+O(d²/n) for d<=sqrt(n)/2. It is at most 1 for all d<=n-1. The orthogonal all-Z factorial tail controls all larger d, including d>n-1 where F_i has zero coefficients. This proves the third expansion.

## Joint Gaussian and sparse crossover

For each wedge the two products in R_s are uncorrelated, with variances v² and u². Distinct wedges are orthogonal (some edge occurs only once). Thus n Var(R_s)= (4/n³)*n binom(n-1,2)(v²+u²)->2(v²+u²). R_w=alpha² R_s. To get the CLT, use the method of moments on the sum of wedges normalized by n^(3/2), simultaneously with the sum of Z_s,e normalized by n. For a term involving k wedges and l single-edge factors, consider the multigraph on distinct edge variables in which wedges are links and singles are marks. Each edge variable must occur at least twice. A connected component with p distinct edge variables is a connected physical edge graph, hence uses <=p+1 physical vertices. In a component with k_c wedges and l_c singles, p<=(2k_c+l_c)/2, so p+1<=3k_c/2+l_c whenever k_c+l_c>=2. Components with only one factor vanish by centering. Equality requires exactly two factors and repeated edges: either two identical wedges or two identical single edges. One wedge plus one single cannot repeat both edges. Components sharing physical vertices reduce the number of free vertex labels and are lower order. Thus only disjoint matched pairs survive at the normalization; all other moment diagrams are O(n^-1/2) or smaller. Wick moments give two independent Gaussians. Boundedness ensures each fixed moment has the claimed negligible remainder, and normal moments determine the distribution. No assumption of independence for overlapping wedges is used.

Taylor expansion of log Q_s gives (2/n)sum Z_s minus (2/n²)sum Z_s² plus O(n^-1); by the law of large numbers the second term tends to -v, and analogously for weak. Since Q_i converges to a strictly positive limit, the three L2 expansions imply the asserted relative residual CLT with F_i.

For tau_n->0, couple with the independent binary orientation signs epsilon on all edges. The centered-Z wedge part has variance O(tau_n²) on the sqrt(n) scale. In the U wedge part replace (1-T_e)/(1-tau_n) by 1: by orthogonality across wedges, the difference at the sqrt(n) scale has squared norm O(tau_n). To see this for a single wedge, the product difference of two independent bounded factors is O_L2(sqrt(tau_n)); each sign product is still centered and different wedges remain orthogonal, whatever the ties. Thus the limiting wedge Gaussian is that of the binary sign system, independent of all tie indicators in the coupling. If n tau_n->lambda>0 then M tau_n diverges, so the ordinary binomial CLT gives (2/sqrt(n))sum Z_s ->sqrt(2lambda)G; if lambda=0 its variance vanishes even if M tau_n does not diverge. The quadratic log drift on the sqrt(n) scale is O_P(sqrt(n)tau_n) ->0 for bounded n tau_n, and exponentiating changes nothing at that scale. For n tau_n->infinity, the tie-count CLT after rescaling by sqrt(tau_n) gives the leading limit; the sqrt(n) relative residual independently retains the binary Gaussian. This proves the crossover.

## Independent second-moment replay

Let v_ij=E Z_i Z_j, u_ij=E U_i U_j, a=v_ij+u_ij,b=v_ij-u_ij,z=2v_ij. The two-path run formula gives the first 1/n correction by separating matching supports r=d and one-wedge supports r=d-1:

    E[X_i X_j]=e^z[1+((a²+b²)-z²-z)/n+O(n^-2)].
    E[X_i Q_j]=(1+z/n)^(n-1),
    E[Q_i Q_j]=(1+2z/n²)^M.

For fixed d the matching binomial ratio is 1/d! times (1-d²/n+O_d(n^-2)), and one wedge contributes (a²+b²)z^(d-2)/[n(d-2)!]. The same factorial/collision bounds above justify the summed error. Thus n E[(X_i-Q_i)(X_j-Q_j)] -> e^z*2(v_ij²+u_ij²). At tau=1/3 the target values are 5e, (5/16)e^(1/4), (5/4)e^(-1/2); these are absolute residual second moments, distinct from relative covariance.

Numerical independent overlap recurrence (floating-point, not used in proof):

| n | strict | weak | cross |
|---:|---:|---:|---:|
|50|13.21736078|.38838556|.75576432|
|200|13.50274995|.39806648|.75759968|
|1000|13.57391022|.40062102|.75805234|
|limit|13.59140914|.40125794|.75816332|

At tau=1/n and n=1000, the same scaled absolute residuals are 2.00801732,1.99198547,1.99202127 approaching 2. With the preceding proof this distinguishes the two Gaussian directions at the crossover.

Replay:
```js
function replay(n,t){const v=[t/(1-t),t*(1-t)/(1+t)**2,-t/(1+t)],u=[1/(1-t),(1-t)/(1+t)**2,1/(1+t)];return v.map((vv,k)=>{let a=vv+u[k],b=vv-u[k],D=Math.min(n-1,65),dp=Array.from({length:D+1},()=>Array(D+1).fill(0));dp[0][0]=1;for(let r=1;r<=D;r++)for(let d=r;d<=D;d++)for(let l=1;l<=d-r+1;l++)dp[r][d]+=dp[r-1][d-l]*(a**l+b**l);let ex=1,fall=1;for(let d=1;d<=D;d++){fall*=n-d+1;let ch=1;for(let r=1;r<=Math.min(d,n-d);r++){ch*=(n-d-r+1)/r;ex+=ch*dp[r][d]/fall}}let q=Math.exp((n-1)*Math.log1p(2*vv/n)),qq=Math.exp(n*(n-1)/2*Math.log1p(4*vv/n**2));return [n*(ex-2*q+qq),Math.exp(2*vv)*2*(vv**2+u[k]**2)]})}
for(let n of [50,200,1000])console.log(n,replay(n,1/3),replay(n,1/n))
```

## Boundary

The second relative Gaussian is a named wedge statistic multiplied by the first lognormal when expressed in absolute coordinates. A scalar edge count is insufficient at the next scale, while triangle–quadrangle overlaps become relevant in later terms. This is a random-model theorem, not a deterministic Hamilton lower bound, nor a proof of a prime or Collatz conjecture.
