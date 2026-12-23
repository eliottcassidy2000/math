# No slicing savings with two equal-modulus normal directions; exact optimal stacks

Ordered circle 35/223, source 000217 README pinned a9d52cd52f439085d5bcb306a8c318cd258878e9. Standalone hypercube/Young-grid geometry. Unlike arbitrary hyperplanes, restrict allowed normals to just two sign vectors with all coordinates equal in absolute value. Their offsets vary arbitrarily. This does not address the unrestricted lower bound.

After reflecting cube coordinates and identifying opposite normals, the two normals can be taken as sum of all coordinates and sum on A minus sum on B, with a=|A|>=1, b=|B|>=1, n=a+b. Quotient {0,1}^n by the two weight counts x in [0,a], y in [0,b]. The allowed slicing hyperplanes are lines x+y=i+theta or x−y=j−b+theta, 0<theta<1, i,j=0,...,n−1. Hyperplanes at integer levels slice no edges strictly, and offsets in a fixed level slice identical edge sets. The n possible levels of the two types are U_i and V_j.

**Theorem.** Exactly n such hyperplanes are needed to slice every cube edge. Moreover:
- If a!=b, the only optimal level banks are all n U levels or all n V levels.
- If a=b, there are exactly a+1 optimal level banks, indexed by s=0,...,a: take the central 2s U levels i=a−s,...,a+s−1, and the central n−2s V levels j=s,...,n−1−s. Empty ranges are omitted. Actual offsets within each chosen level interval are free.

Proof: every grid edge is present in the cube quotient. Its two possible slicers give one edge in a bipartite graph on the U and V levels. Thus choosing slicing levels is exactly vertex cover. A horizontal grid edge from (x,y) gives pair (i,j)=(x+y,x−y+b); a vertical edge gives (x+y,x−y+b−1). A U_i row has a contiguous interval of V neighbors: allowable x at fixed x+y=i range in an interval, horizontal and vertical pairs alternate adjacent values, with only the two boundary exclusions. Its inclusive endpoints are

L_i = b−i−1 for i<b, i−b for i>=b;
R_i = i+b for i<a, n+a−i−1 for i>=a.

Write this interval as [L_i,R_i]. For an interval J=[s,n−1−k] with s,k>=0 and s+k<=n−1, count U rows whose entire neighbor interval is contained in J. The excluded rows (those with L_i<s or R_i>n−1−k) form the union of the clipped intervals B_s=[b−s,b+s−1] and A_k=[a−k,a+k−1] within [0,n−1]. We claim this union has size at least s+k, with equality (for s+k>0) exactly when a=b and s=k.

Here is the interval proof. Exchanging the roles of the two intervals and reflecting the index i about (n−1)/2 if needed allows s>=k and b<=a. If s<=b, B_s has size 2s>=s+k. For equality s=k>0, both intervals are unclipped and equally long; exact coincidence requires a=b. If s>b and b+s>=n, B_s is full, a strict bound. Otherwise B_s starts at 0 and has size b+s. If b>k this is strictly enough. If b=k, A_k reaches n−1 while B_s does not, giving strictness. If b<k, A_k reaches n−1 and has size b+k; either the intervals are disjoint, giving total 2b+s+k>s+k, or together they fill the ground interval. This proves the claim.

Consequently at most |J| U rows have their neighbor interval wholly contained in J. For any subset S of U, decompose its union of neighbor intervals into contiguous components J. Every row lies wholly in one component, so summing gives |S|<=|N(S)|. Hall yields a perfect matching, and the bipartite cover minimum is n.

For equality |N(S)|=|S| all nonempty components J must attain the interval bound and S must contain all eligible rows. If a!=b, only J=whole ground interval is tight, forcing S=all U (apart from S=empty). If a=b, all tight intervals are centered J=[s,n−1−s], mutually nested so only one such component. Its eligible U rows are the two outer sets i<a−s or i>=a+s. Any minimum cover of size n is (U minus S) union N(S) for a tight S, as its included V levels must cover all neighbors of omitted U levels. This yields precisely the stated central level banks, including the two pure banks. There are no duplicates in a minimum bank since duplicating a level would leave fewer than n distinct vertices in the cover.

Exact finite checks: every a,b=1..6, every U subset (15,876 checks), enumerated the grid pairs and counted all tight Hall sets. Exactly two tight sets for unequal sides, a+1 for equal sides, including full and empty. At a=b=4 (n=8) there are five optimal banks, with central split sizes (0,8),(2,6),(4,4),(6,2),(8,0). This directly realizes the user's even/odd matrix diagonal distinction on a restricted tournament tiling cube.

## Three archive roots and peer
- [March staircase Young diagram source–sink hook stripping](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5): outer U weight rows and inner reversed V diagonals now give an exact slice-cover duality via Hall.
- [March anti-diagonal blue source self-loop ledger](https://github.com/eliottcassidy2000/math/commit/1e5d6a498e1b05a4d5c135a625ebf207778761c2): named flips at a transitive tournament are the original cube edges, whose two weight counts give this projection (not their isomorphism quotient).
- [March Cayley helix complex diagonal](https://github.com/eliottcassidy2000/math/commit/98aa8244a8125ad387ede932859964bd81c94bef): equal block sizes are exactly the orthogonal pair of allowed sign normals, and exactly when mixed optimal stacks become possible.
- Peer [distributive-lattice Ferrers slicing reduction](https://github.com/eliottcassidy2000/math/commit/2dc93bbb8302579b0c1a09ea41d5f7d71e1f4339) restricts the vertex domain; here we keep the whole cube and restrict two normal orientations. The barriers are distinct.

This solves the two-direction equal-modulus slicing model completely. With a third direction the level cover becomes a three-partite hypergraph and Hall no longer suffices. No unrestricted hypercube slicing or Collatz proof.
