# General source cancellation and exact regular pentagon centroid flows

Ordered session 143/223, manifest 000102-functions-harder-than-permutations, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent tournament harmonic analysis following 098's tetrahedral divergence and 101's two-thirds sharp deletion boundary.

Let T regular on n=2r+1 vertices. Give every j-subset one unit, distributed uniformly over its top SCC. Relative to uniform distribution on the whole subset, the centroid correction contributed by ALL subsets having a Condorcet source is zero at every vertex, for every j>=2.

Proof: v is such a source in C(r,j-1) subsets; it is a nonsource member in r*C(r-1,j-2) subsets with a source, because each of its r inneighbors supplies a source whose other outneighbors can be chosen freely. These counts satisfy r*C(r-1,j-2)=(j-1)C(r,j-1), with binomial coefficients zero outside their valid ranges. The source correction +(j-1)/j and nonsource correction -1/j cancel identically. Strong subsets contribute no correction at all. Thus only genuine multi-vertex top SCCs can break uniformity.

## Exact fifth centroid law
The only possible nonstrong five-vertex subsets without a source have top SCC of size3 or4 (a size-two SCC is impossible). Define a_v^{3,2},b_v^{3,2} as counts of those with top size3 in which v belongs to top/bottom respectively. Similarly a_v^{4,1},b_v^{4,1} for size4 top. Then
60*(x_v^(5)-C(n-1,4)/5)
 = 8 a_v^{3,2}-12 b_v^{3,2}+3 a_v^{4,1}-12 b_v^{4,1}.
Each top-3/bottom-2 pentagon contributes two equal-weight layers (8,8,8,-12,-12), and each top-4/bottom-1 pentagon contributes (3,3,3,3,-12). These are exact zero-sum named flows. The earlier size4 law is precisely the top-3/bottom-1 special case with denominator12.

This clarifies the n9 census: at size4 the only divergence mechanism is tetrahedral 3→1, while at size5 two genuinely distinct pentagon divergences may compete. Four regular n9 types balance both and all higher sizes are forced flat by 101. One extra type balances the tetrahedral flow but not the pentagon flows. The source rail cannot explain the difference.

## Near-boundary cut leakage
For completeness, in a regular n=3k tournament, deleting k+1 vertices U and leaving a cut A→B of size 2k-1 forces a,b in {k-2,k-1,k,k+1}, a+b=2k-1. Exactly
e(A,U)=a(k+1-b)/2,
e(U,B)=b(k+1-a)/2.
Thus an extreme split a=k-2,b=k+1 has zero A→U leakage (A itself a regular module), whereas a=k-1,b=k has precisely (k-1)/2 and k leaking arcs on the two shores. This follows directly from the equal score balances, not a statistical model.

Three roots: degree2/degree3 Moore and the 3→5 triangle/pentagon checks, prior 3+1 tetrahedral symmetry and hypergraphs, and Gilbreath's first-hit boundary requiring named rather than aggregate leakage. The pentagon flow is a new exact layer dictionary, not a claimed unrestricted Gauss-circle or Chan–Pak proof.
