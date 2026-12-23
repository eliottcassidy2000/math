# Exact extremal chirality of the four-vertex tournament metagraph

Session 118/223, [pinned 000014 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md). The formal specification motif motivates an exact invariant and integer equality audit. Standalone tournament mathematics; no cryptographic standard details.

Let C(T) count 4-subsets inducing a directed triangle plus a dominating source, minus the count of a directed triangle plus a dominated sink. This is the first nontrivial converse-odd rooted invariant: on 3 vertices all types self-converse, and at size4 the two triangle-plus-point types form the only converse pair (the transitive and strongly connected types are self-converse). Let d_v be outdegree and a=(n-1)/2.

**Exact score identity:** C(T)=(1/3)sum_v(d_v-a)^3 = (1/24)sum_v(2d_v-(n-1))^3.

Indeed on each 4-set sum_v(d_v^S-3/2)^3 is +3, -3, or 0 for source+triangle, sink+triangle, and the other two types. Write the three incident edge signs on a 4-set as eps_i, so cubing their sum gives 7 sum eps_i+6 product eps_i. In the complete sum linear terms cancel by antisymmetry. Remaining C=(1/4)sum_v e_3(eps_v). For each vertex S_v=sum eps_v=2d_v-(n-1), Newton's elementary identity is 6e_3=S_v³-(3(n-1)-2)S_v. Again sum S_v=0. This proves the formula.

## Exact maximum for every n>=4
Choose m according to n=8j+r:
 
 r: 0 1 2 3 4 5 6 7
 m: 6j, 6j+1, 6j+1, 6j+2, 6j+3, 6j+3, 6j+5, 6j+5.
 
For n>=4 these choices are valid (j=0, r=4..7 included). Then
 
 max_T |C(T)| = (n-m) m (m² - [1 if m odd else 4])/24.
 
Extremizer: a near-regular tournament of size m (regular when odd, the degrees split evenly between m/2-1 and m/2 when even), dominated by a transitive shore of n-m vertices. Such near-regular tournaments exist: for even m delete a vertex of a regular tournament of order m+1; regular odd tournaments use circular forward half-arcs. Its chirality score is (n-m) times number of internal directed triangles in the core. All-core score is zero by degree symmetry; exactly two or three external vertices cannot create a directed triangle, and an external single vertex contributes +1 precisely for each core triangle. Triangle count binom(m,3)-sum_v binom(d_v,2) equals m(m²-1)/24 for odd m, m(m²-4)/24 for even m. Reversal gives the opposite sign.

## Discrete convex majorant: proof of optimality, not a fitted extremizer

Set f(x)=(x-a)^3 and R=3a-(m-1)=(3n-1)/2-m. On the integer scores 0,...,n-1 build convex g equal to a line ell(x) for x<m and f(x) for x>=m. We need ell>=f on integers x<m, ell(m)<=f(m), and equality at the core degree(s).

When m even, take ell through u=(m-2)/2 and u+1. The third root of f-ell is R, so f(x)-ell(x)=(x-u)(x-u-1)(x-R). The first two factors' product is >=0 for every integer; thus m-1<=R<=m is sufficient. When m odd, take u=(m-1)/2. If m-1<=R<=m use the tangent at u (double root, third root R). If m-2<=R<=m-1 use the line through u-1,u, whose third root is R+1. If m<=R<=m+1 use the line through u,u+1, whose third root is R-1. Each case has the same sign property and equality at u. The tabulated m satisfies the appropriate interval: even m needs (3n-1)/4<=m<=(3n+1)/4, odd m needs (3n-3)/4<=m<=(3n+3)/4. Direct substitution of residues mod8 verifies the table. At n=5,11,13 modulo8 (r=5 or3 where applicable), a neighboring m can also satisfy it, accounting for finite ties.

Convexity of the integer sequence g: slope constant below m, first crossing slope at least the line slope since f(m)>=ell(m); also at most f(m)-f(m-1) since ell(m-1)>=f(m-1). Cubic f is convex from m-1 onwards (m-1>=a), so all slopes nondecreasing. Piecewise linear interpolation is convex.

Every tournament degree sequence is majorized by the transitive sequence 0,1,...,n-1: for any k vertices their total outdegree is at least binom(k,2) by internal arcs, and the total is binom(n,2). This is exactly the prefix-sum condition for sorted scores. By convex majorization, sum f(d_v)<=sum g(d_v)<=sum_(i=0)^(n-1) g(i). For the stated construction the core scores have sum binom(m,2), and all lie on f=ell. Therefore its sum f equals sum of ell on i=0,...,m-1 plus sum f(i) on i>=m, attaining the majorant. Exact proof for every n, without enumerating tournaments.

As n→infinity with m/n→3/4, max |C|/binom(n,4) tends 27/256. Finite independent enumeration of every sorted integer tournament score sequence satisfying the prefix-sum and total conditions through n16 agreed: maximum for n4..16 is 1,2,5,10,16,28,42,60,90,120,165,220,280. n16 alone has 1,799,659 sequences.

## Connection to the metagraph oscillator
The earlier [growth oscillator](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session248_recursive_symmetry_20261110/OSCILLATOR.md) identifies invariant support levels and decay rates. Converse acts on a Walsh monomial by (-1)^(number of edges). The first odd primitive is at support4 (the sum of source-triangle minus sink-triangle). A four-vertex local term has zero conditional mean on each three-vertex deletion since all three-vertex types self-converse. Its fair variance is 1/4 (8 of64 labelled boards per source/sink type), and distinct four-set terms are orthogonal by conditioning on their shared vertices. Thus Var(C)=binom(n,4)/4. Under rate-one vertex refresh the first odd mode decays exp(-4t), unlike the first unrestricted support3 mode exp(-3t). The extremal amplitude of this specific first converse-odd oscillator is now exactly known at every size. It is NOT the ratio of self-converse classes and not a formula for A000568.

## Archive roots
- [heat covariance sequences](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/sequence_gf_20261110/heat/README.md): support-size vs edge-size clocks, now an exact extremal amplitude.
- [metagraph recursion native audit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session105_metagraph_recursion_20261029/audit_native/REPORT.md): rooted orbit multiplicities and detailed balance, distinct from this converse-odd linear statistic.
- [meta-tournament reflection](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-meta-tournament.md): original four-to-five class geometry; here a concrete polynomial marks the 4-vertex asymmetry.
- [Peer converse doubling theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5876d9379654465172cd1cd59cc5d802fd04b918/frontier/self-converse-tournament-automorphism-countdown-doubling.md) constructs self-converse realizations. Those have C=0 identically; our construction maximizes opposite chirality without a group-order constraint.

No implication for unrestricted #151, Andrica, or A000568 closed formula.
