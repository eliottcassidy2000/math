# Exact least-reserve kernel for heterogeneous complete-coordinate repair

This extends the [two-exception tariff](https://github.com/eliottcassidy2000/math/commit/7d54068c08c5c2cdc40397656967182592f016ad) and [Gauss's independent strict-majority kernel](https://github.com/eliottcassidy2000/math/commit/a4684f8dfde19af1fd30b09c0ff59189be1630ee). It handles arbitrarily deep exceptional factors, constructs the least local reserve by downward propagation, and permits an exact equal-factor quotient.

Recall B_m; upward edge into T has weight w(T)=product_(i in T)r_i. Good means |T|=m mod 2, Bad the other parity. Two edges conflict iff they form a directed two-edge path. Weighted Hall deficiency of Bad demands against Good capacities is the extra optimum saving over Good.

## General least-reserve algorithm

For a set C of Bad heads, retain all incoming Bad edges at heads in C and every Good neighbor of those edges. In particular reserve all outgoing Good edges at each T in C, and all Good edges entering each immediate predecessor V=T-i. For any noncritical head U, its outgoing Good bank is disjoint from other noncritical heads' outgoing banks. It can pay all of its own incoming Bad demands if
sum_(j notin U: U+j notin tail-bank(C)) r_j >= |U|,
where tail-bank(C)={T-i: T in C, i in T}. (Outgoing edges of different critical heads never share the same source U.)

Start C with every locally deficient Bad head: in omitted-coordinate notation J=[m]\T (odd size), the exact condition is sum_(j in J)(r_j+1)<m. Then repeatedly insert any head U failing the displayed residual capacity inequality. This process is monotone, and its least fixed point is exact: every outside demand is independently covered by an unreserved outgoing bank; the restricted optimum flow and these local allocations coexist. Conversely every restricted Hall witness is a full-network Hall witness because its entire Good neighborhood is retained.

No full-cube traversal is necessary. When T enters C, only heads U=T-{i,j}, two coordinates removed, can newly lose residual capacity. Process descending head sizes; enumerate initial shadows by the weighted-sum test above, then queue only two-deletion descendants of retained heads. After processing a head, larger heads never change. This is an exact output-sensitive kernel; it gives the smallest C satisfying this sufficient local-allocation rule (not necessarily the minimum among all possible flow kernels).

## Explicit heterogeneous collar with arbitrary exceptional depths

Call indices with r_i>=m-1 large, L; the complement E consists of k exceptional factors, no lower bound beyond r_i>=1. For a Bad head U let J=E\U, e=|J|, ell=|L\U|. If J is nonempty let
u(J)=max_(j in J) max(0,ceil((m-3-r_j)/2)).
Reserve every Bad head with
J nonempty and ell <= e-1+2u(J).
This contains the least-reserve closure and preserves the exact Hall deficiency. In particular if every exceptional r_i>=m-3 then u=0, giving Gauss's strict-majority collar. It is new that weaker factors enlarge the collar by exactly this sufficient two-layer budget separately for every named missing set.

Proof. Write f(J)=e-1+2u(J) for J nonempty and f(empty)=-1; it is monotone under inclusion. At a head U outside the collar a Good edge U->U+j can be reserved only if U+j=T-i for some critical T. This requires T=U+{i,j}. If J empty none can be reserved; at least one large coordinate is absent since U is Bad. If J nonempty, parity gives ell>=f(J)+2. If ell>=f(J)+4, adding two coordinates leaves ell' >=ell-2 > f(J') for any J' subset J. Hence no outgoing large edge is reserved, and any one large edge pays |U|. At the remaining boundary ell=f(J)+2 all edges adding a missing exceptional j are unreserved: the potential T loses at least one exceptional omission, so its threshold drops by at least one while its large omissions drop by at most one. Also
|U|=m-e-ell=m-2e-1-2u(J)<=m-3-2u(J)<=r_j.
Thus just one such exceptional edge pays the whole incoming bank. Distinct U spend disjoint outgoing edges, proving the claim.

For fixed k and u_max, the number of retained heads is at most sum_(J subset E, J nonempty) sum_(ell<=|J|-1+2u(J)) binom(m-k,ell). The Bad-node count is O_k(m^(k+2u_max)); the Good neighbors have at most one extra power of m. This replaces the full m*2^(m-1) edge stock with a polynomial kernel when only finitely many factors lie finitely far below m-3.

## Equal-factor exact symmetry quotient

Any blocks of equal r values induce coordinate permutations preserving all capacities, conflicts, the initial deficient heads, least closure, and analytic collar. In the directed mincut network, the inclusion-minimal optimal source side is invariant: minimum cuts are closed under intersection, and group action preserves optimality. Therefore collapse each orbit of retained Bad edges and Good neighbors into a single node of total orbit capacity; put an infinite conflict arc whenever some pair in the two orbits conflicts. This solves the exact restricted problem because an invariant minimizer exists. An edge orbit is determined by which exceptional coordinates are missing, the number missing in each equal-large-factor class, and the class or named exceptional coordinate of the marked edge. With s distinct large-factor values, the size depends on the bounded omitted count and s, rather than on the identities of all large coordinates (apart from binomial capacities). In particular for a single common large value it is bounded in terms of k,u_max only, even as m increases.

## Finite replay

156 heterogeneous profiles at m=3..8, k=0..m with varied factors down to 1: checked every outside residual allocation and exact BigInt full-versus-collar flow equality. Examples (m=8): r=(1,14,8,15,9,16,10,17) retains 217 of 512 Bad edges, deficiency 121195248; r=(1,4,1,15,9,16,10,17) retains 409 edges, deficiency 5050256. Least-closure head counts for the latter are 105 of 128 versus 107 in the analytic collar. For (5,5,7,8,9,10,11,12), only 8 heads are retained (two size-7, six size-5). The local-allocation proof is not contingent on these checks.

Three archival bridges: [primitive-conductor Ferrers shadows](https://github.com/eliottcassidy2000/math/commit/34db960fc41ec66e7158f1d1f6e42bc805ab6da1) price a named downset rather than raw volume; [F=U+S floor-staircase matching switches](https://github.com/eliottcassidy2000/math/commit/db2050da6143cc3b73acea3112169e0425a1d015) isolate the marked boundary before summing; [Paley/Wang orbit compression](https://github.com/eliottcassidy2000/math/commit/379fd208270905a7fc505550647ec50dc6e7c055) illustrates orbit-wise exact calculation. Here the least cut, rather than an arbitrary orbit average, ensures integral symmetry. Full-coordinate marks only, not unrestricted Erdős #151 or the pi digit conjecture.
