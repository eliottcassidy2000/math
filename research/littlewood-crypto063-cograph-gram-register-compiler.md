# 063: Recursive join/union Gram compiler excludes all weighted cograph components at order17

Scope: [000063-lpn-lwe-reduction-toolkit](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000063-lpn-lwe-reduction-toolkit) is cryptographic; manifest only inspected. Independent tournament spectral recursion continuing [062](https://github.com/eliottcassidy2000/math/commit/8b34405c2892fc4fa6b0b424b00d57132475a21d).

For the n17 diamond conjecture, ALL Gram defects of cost≤24 whose connected support components are cographs (graphs recursively generated from singleton vertices by disjoint union and complete join), each with a uniform integral edge weight possibly different from component to component, are now excluded. An exact recursive invariant compiler generated 6,260 connected component records and 242,416 multiset nodes. Three scalar singularity hits occur, but ALL fail the Pfaffian fourth-power check.

## Exact compositional compiler
Fix uniform edge weight w, m=15. For a graph H with adjacency weights w, M=mI−4H is invertible because m/4 is noninteger rational. Record
(v,e,R,N,D)=(vertex count, edge count, 1^T M^-1 1, ||M^-1 1||², det M).
Singleton record (1,0,1/m,1/m²,m). For disjoint union, v,e,R,N add and D multiplies.
For complete join of records A,B, new edge count e=e_A+e_B+v_A v_B; cross-block M entries −4w. Define d=1−16w² R_A R_B, f_A=(1+4w R_B)/d, f_B=(1+4w R_A)/d. Then
R=R_A f_A+R_B f_B,
N=N_A f_A²+N_B f_B²,
D=D_A D_B d.
Proof: solve the two scalar equations for sums of the inverse applied to 1 on each shore; inverse vector in each shore is its old vector multiplied by f_A or f_B. Block determinant lemma gives D. No d can be zero (again m/4 cannot be eigenvalue of integral weighted adjacency).

Thus cograph generation is exactly computable from this five-register record, without retaining a graph shape. Distinct records suffice for further joins/unions because formulas depend on nothing else. Keeping a representative shape only assists explanation of hits.

## Exact recursion and result
For each w in {1,-1,2,-2,3,-3}, cap edges at floor(24/(2w²−w)). For n=2,...,17, split n=a+b, 1≤a≤b, combine all records in smaller sizes/budget buckets by union and join, discard edge counts above cap, dedup by (v,e,R,N,D). Join outputs are connected; keep a separate set for them. This enumerates every cograph since recursive unions/joins define the class. No heavier weight can meet budget even at one edge.

Record counts (all / connected over sizes1..17): w1 375810/6216; w−1 1698/33; w2 215/7; w−2 62/2; w3 33/1; w−3 33/1. Connected total6260. For each record define δ=R−v/15 and cost=e(2w²−w). Enumerate multisets with size≤17,cost≤24 (sort record list by cost, recurse with nondecreasing index). Test Σδ=−32/15. At each hit combine D multiplicatively and N additively, including isolates; require −D/N odd integer fourth power per 057.

Only three hits:
1. K3 weight2 plus K4 weight1, ten isolates, cost24; ratio282463823767236328125/157, nonintegral.
2. Uniform weight1 complement of C4+C4 on8, nine isolates, cost20; ratio227327708058837890625, v_3=10.
3. Uniform weight1 complete join of independent2 with disjoint union of K4 and five isolates (11 named sites), six additional isolates, cost24; ratio38378236924896240234375/103, nonintegral.

No hit passes. The third candidate is a genuine irregular, non-complete-multipartite cograph, newly excluded by the fourth-power test rather than scalar resolvent.

## Reproduction skeleton
```
for weight w with edge budget E:
 all[1,0]={singleton}
 for n=2..17:
  for a=1..floor(n/2):
   for records X in all[a], Y in all[n-a]:
    U=union(X,Y); insert if U.e<=E
    J=join(X,Y); insert into all and connected if J.e<=E
 dedup each bucket by (R,N,D) (v,e are bucket keys)
types=all connected records across weights
recurse over nondecreasing type index, size≤17, cost≤24
if sum(delta)==-32/15:
  accumulate exact N,D including isolates
  test integer fourth power of -D/N
```
Fractions reduced by gcd throughout; D computed with exact integer product (the rational denominator divides the product by determinant identity).

## Dictionary
The user's repeated currying idea (recursive joins/unions), tournament staircase/hypergraph skeleton, and absolute-shtuka local-multiplicative height compatibility appear literally in the five composable registers. The peer's two-leg conditional entropy and rank coupling inspire retaining both norm and determinant rather than just R. Any improving n17 defect now needs a non-cograph support component or nonuniform weights within a connected component. Unrestricted max remains 700..706.
