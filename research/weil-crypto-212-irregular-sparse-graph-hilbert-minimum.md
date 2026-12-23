# Sharp sparse irregular Hilbert minimum: triangles and one residual path

**PROVED.** Read [crypto-notes 212, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture/README.md). Extend [Hadamard's degree-bound clique minimum](hadamard-fr-berg-graph-monomial-sharp-hilbert-minimum-20261223.md) to the irregular fixed-edge-count regime. This is an exact monomial graph subclass, not generic Fröberg attainment or a result on algebraic attacks.

For a graph G, write I_G(z)=Σ independent-set counts i_j z^j. The squarefree graph ideal quotient has Hilbert series I_G(z); the ordinary quotient by x_i x_j for edges has Hilbert series I_G(z/(1−z)). Both are therefore minimized simultaneously whenever I_G is coefficientwise minimized.

## Exact coefficientwise minimum at maximum degree two

Fix n≥3 and m≤n. When m≤n/2, the minimizing graph is a matching of m edges plus isolated vertices, even if arbitrary maximum degree is permitted.

When n/2<m<n, put w=2m−n=3q+r, r=0,1,2. Among all graphs with max degree≤2 and these n,m, a simultaneous all-degree minimizer is:
* q disjoint triangles;
* n−m paths, all P2 except one P_(r+2) if r>0.

The polynomial is (1+3z)^q (1+2z)^(n−m) if r=0, or (1+3z)^q I_P(r+2)(z) (1+2z)^(n−m−1) otherwise.

For m=n, all components are cycles. If n divisible by 3 choose all triangles; otherwise choose as many triangles as possible plus a single C4 (n≡1) or C5 (n≡2). This also simultaneously minimizes every coefficient.

## Coefficientwise transformations

Write P_j=I_(path on j vertices), C_j=I_(cycle on j vertices). P_0=1, P_1=1+z, P_j=P_(j−1)+zP_(j−2); C_j=P_(j−1)+zP_(j−3).

First, if there is an isolated vertex x and a vertex v with ≥2 neighbors, move edge vw to xw. This does not increase any independent-set count: any independent set in the new graph but not the old includes v,w and excludes x; replacing v by x gives a distinct old-but-not-new independent set (because xw is a new edge). It retains cardinality and injects. Repeat until matching if m≤n/2, or until no isolates if m>n/2 (decreases total degree excess above one). Under max degree two the moves preserve that cap.

Now paths and cycles exhaust components. Splitting P_j to C3+P_(j−3) for j≥5 is coefficientwise nonincreasing: differences begin at zero for j4, z³ for j5 and satisfy path recurrence. Splitting C_j to C3+C_(j−3) for j≥6 has positive initial differences 2z³, z³, z³+2z⁴ at j=6,7,8 and then the cycle recurrence. Thus residual paths have sizes 2,3,4 and residual cycles sizes 4,5 (apart from triangles).

When m<n there is a path. Eliminate a residual cycle C_a, a=4,5, together with a residual path P_b,b=2,3,4, replacing by q' triangles and one residual path, q'=floor((a+b−2)/3), residual size a+b−3q'. The six polynomial differences in (a,b) lexicographic order are z³, z³+2z⁴, 2z³+6z⁴, z³, 2z³+5z⁴, 2z³+6z⁴. All nonnegative. Then combine pairs of non-P2 paths:
P3+P3→P4+P2 (difference z⁴),
P3+P4→C3+2P2 (z³+3z⁴),
P4+P4→C3+P3+P2 (z³+3z⁴).
The number of non-P2 paths decreases, leaving the asserted residue configuration. If m=n there are no paths; combine C4+C4→C3+C5, C4+C5→3C3, C5+C5→2C3+C4, with differences z³+4z⁴, 3z³+10z⁴, 2z³+7z⁴. Each replacement preserves n,m and reduces the number of nontriangle cycles. Multiplicativity of independence polynomial on disjoint unions proves the entire coefficientwise statement.

## Exact cubic minimum even without a degree cap

Let W=Σ_v binom(deg v,2), T=triangle count. The cubic quotient coefficient is

    binom(n+2,3)−mn+W−T.

The excess W−T is the number of open wedges plus twice the triangle count. Since T≤W/3 and convexity of integer degrees gives W≥max(0,2m−n) for m≤n, the exact minimum for m<n is max(0,ceil(2(2m−n)/3)). The graphs above attain it. In particular the sparse irregular minimizer is not an arbitrary union of filled cliques; one residual path can be forced by the degree sum.

For m=n, W−n=(1/2)Σ(deg−2)². If all degrees two, only cycles occur: maximum triangle count is n/3 when divisible, floor(n/3)−1 otherwise, giving the all-degree candidate's cubic value. If not all degrees two, W≥n+1. For n≡0 or1 mod3, ceil(2W/3) already meets or exceeds that value. For n=3q+2, the only possible improvement would need W=n+1=3(q+1) with every wedge closed, so the graph would be a union of cliques with exactly one degree-one and one degree-three vertex (degree-square deviations sum2). But a degree-one vertex in a clique component must be paired with another degree-one vertex. Contradiction. Thus the same minimum holds at degree3 for *all* graphs at m=n, namely 2q if n=3q, 2q+2 if n=3q+1, 2q+3 if n=3q+2.

Exact exhaustive all graphs n=3..6 with m≤n (10,652 graphs): the cubic optima match, and every max-degree-two comparison is coefficientwise above the stated graph polynomial. We make no all-degree optimality claim for arbitrary degree≥3 graphs in the m>n/2 regime.

## Archive and peer

* [Hadamard clique minimum](hadamard-fr-berg-graph-monomial-sharp-hilbert-minimum-20261223.md) supplies the regular degree-bound framework and wedge-minus-triangle term.
* [Switched-clique cycle Hilbert series](littlewood-crypto212-switched-clique-cycle-hilbert-series.md) retains seams between closed clique pieces; the explicit residual paths here measure precisely what cannot be closed under a fixed edge sum.
* [Prior odd-degree graph carry Hilbert optimum](weil-crypto212-odd-degree-graph-carry-optimum-hilbert.md) gives earlier examples K4, K3,3 and Petersen; the present proof classifies the sparse, irregular degree-two range in every size and all orders.
* Peers' exact fixed-volume square-margin closure similarly exploits degree budgets rather than assuming individual regularity. The triangles with one path remainder are a literal 3-vertex/4-vertex boundary transition in this model.

No general Fröberg equality, planar Jacobian, Erdős #151 or absolute shtuka result.