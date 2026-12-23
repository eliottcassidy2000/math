# 053: Exact 13-vertex conference tetrahedron optimum by sparse signed Gram resolvents

Scope: [000053-pke-from-lpn-beyond-alekhnovich](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000053-pke-from-lpn-beyond-alekhnovich) is cryptographic; manifest only inspected. Independent tournament extremal geometry, continuing [049](https://github.com/eliottcassidy2000/math/commit/e8a33a73ac8daf6edffec6fa250ffcb67b96d27f) and [052](https://github.com/eliottcassidy2000/math/commit/8b7b7832cd8e002d0c55e702de5d945d2d928e06).

**The exact maximum conference four-subsets at n=13 is K=220.** The upper bound is a finite exact signed-component resolvent certificate, not exhaustive enumeration of tournaments. It eliminates all potential K=222,224,226 at once. A 16-vertex skew conference supplies the matching lower bound by deletion.

## Reduction
The variance deficit identity gives K=232.375−Var(C). For any 5-set its induced conference count is even: switch a named vertex to universal source, count cyclic triples in the remaining four plus its own conference indicator. In a four-vertex tournament, the cyclic triple count is odd iff conference (the 4 ordinary iso types have counts0,1,1,2). Thus in an odd-order tournament K is even, because every 4-set belongs to an odd number n−4 of 5-sets.

Use the canonical outdegree-parity switch of 026. For n=13 all outdegrees even, so off-diagonal Gram entries are 1 mod4 by 051. Write G=11I+J−4H where H is symmetric integral with zero diagonal. Then
16 Var(C)=78+8 e(H), e(H)=Σ_{i<j}(2H_ij²−H_ij).
This follows from G_ij=1−4H_ij and the variance identity. By the odd-order lower bound and parity of K, every improvement over K220 has e(H)≤11. Each nonzero H edge costs at least1 and weight can only be 1,-1,2,-2 with respective costs 1,3,6,10.

Odd skew A is singular, so G is singular. M=11I−4H is invertible because an integer matrix cannot have noninteger rational eigenvalue 11/4 (its monic characteristic polynomial has integral coefficients). The determinant lemma gives 1^T M^{-1}1=−1. For a connected weighted defect component W of size v define the rational contribution
d(W)=det(M_W+J)/det(M_W)−1−v/11.
Subtracting the isolate baseline, the necessary singularity condition on ALL components is Σ_W d(W)=−24/11. It depends only on sizes and total cost, so component multiset DP gives a finite exact certificate without generating a single tournament.

## Exact enumeration certificate
Connected simple unweighted supports by edge counts 1..11: 1,1,3,5,12,30,79,227,710,2322,8071. Generate them by adding a leaf or a missing edge to a connected smaller graph; completeness follows by removing a nonbridge edge from a cycle or a leaf from a tree. Canonicalization by equitable color refinement and individualization is complete; twin pruning uses an actual transposition automorphism. Decorate each support edge with the four allowed integer weights; total cost≤11. Determinants via integer Bareiss elimination and fractions by gcd. Dedup component contributions by (vertex count,rational number) because that is all the necessary singularity test uses. DP adds any component and retains total ≤13 vertices. Exact counts are:
* decorated connected candidates by cost 0..11: 0, 1, 1, 4, 7, 21, 52, 150, 446, 1408, 4687, 16482;
* distinct component contributions: 0, 1, 1, 4, 6, 16, 42, 115, 341, 1104, 3704, 13176;
* multiset DP states: 1, 1, 2, 6, 13, 33, 91, 248, 722, 2227, 7090, 23593.
At NO cost ≤11 did any DP state reach −24/11. Hence no improving tournament exists.

## Reproduce in pseudocode (exact integer arithmetic)
```
L[1] = {single edge}
for e=2..11:
 L[e] = canonical_dedup(all graphs from L[e-1]
         by one new leaf or one missing edge)
for e=1..11:
 for graph in L[e]:
  for labeling every edge h in {1,-1,2,-2}:
   b = sum(2*h*h-h); skip if b>11
   M=11I-4H
   delta=(det(M+J)-det(M))/det(M)-|V|/11
   C[b].add((|V|,delta))
DP[0]={(0,0)}
for b=1..11:
 for j=1..b:
  for (v,d) in C[j]:
   for (u,e) in DP[b-j]:
    if u+v<=13: DP[b].add((u+v,e+d))
assert all d!=-24/11 in DP[0..11]
```
The exact rational determinant calculation never encounters a zero denominator by the integer-eigenvalue argument. Repeated components are allowed in DP; isolated vertices were already accounted for by baseline 13/11. The support canonicalization can instead use any ordinary graph-isomorphism routine; no vertex or weight restrictions other than budget and connectedness occur.

## Matching witness
A skew conference exists at order16 by doubling the order2 skew matrix using block construction [[A,A+I],[A-I,-A]] (orthogonal square -(2m-1)I when previous square=-(m-1)I). Switch a source and delete it to obtain a doubly regular order15; delete two further vertices. Formula 048 at t=3 gives Var=78/16+9−1.5=12.375, K=220. Alternatively independent randomized local optimization on 120 restarts, 40,000 flips each, returned the same K220; this search was only exploratory and is not part of upper-bound proof.

## Dictionary
This is a literal finite-cut pruning proof via resolvent gluing rather than numeric coincidence. The earlier 1/8 wedge first-crossing certificates, tetrahedral Gram blocks, and S-unit height/register compatibility supplied the right move: preserve each named connected component's rational contribution and only then merge. The peer's folded-cycle spectral dictionary and Moore break-divisor witness enumerations motivate the component compression. It proves the n=13 optimum, not all n or Chan–Pak/Moore-57.
