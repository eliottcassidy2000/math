# The optimal homogeneous Chan–Pak moment probe is a binary-matrix permanent

Build a tournament around a nonempty old tournament T. Each added vertex either dominates *every* old vertex (a source relative to T), or is dominated by *every* old vertex (a sink relative to T). Orient edges among the new vertices arbitrarily. These are homogeneous attachments, so H of the enlarged tournament is a linear combination of P_r(T), the counts of ordered covers of T by r nonempty paths. Read the coefficient by retaining each old run as a placeholder in a skeleton: orientation of cross arcs is independent of the individual old vertices. Since F_b(T)=Σ_r binom(b,r)P_r(T), the top coefficient in the F basis is the same.

Between any two successive old runs, the new subpath starts with a sink and ends with a source. They cannot be the same vertex. Thus to see P_(j+1) one needs at least 2j new vertices. This proves optimality of the [iterated moving-mark fork](https://github.com/eliottcassidy2000/math/blob/be72ccc86eced99f7e8487301e924188198f728a/research/hadamard-chan-pak-moving-mark-moment-fork.md) among homogeneous probes, even if all new-to-new arcs are freely chosen.

With exactly 2j new vertices, any skeleton for the top moment uses exactly j sinks and j sources. It has no new vertices at either end; each gap uses exactly one sink followed by one source. Write the j-by-j binary matrix B with B_xy=1 if new sink x points to new source y. All gaps together are a perfect matching in B, and all j! orders of the matching work. Thus the top coefficient is exactly

    j! perm(B).

In particular every 0–1 matrix is physically realized by the cross-arc choices, and the internal arcs of both added shores are completely irrelevant to this top coefficient. They are free to optimize the lower moments. The sharp minimum positive coefficient is j! (take B=I), the maximum is (j!)² (take B all ones), and absence of the top moment is Hall's matching obstruction. In the iterated fork the relative sources and sinks have a single reversed arc per pair, giving B=I and explaining the factorial without the recursion. Using complete cross orientation maximizes the readout at the same exact vertex cost. This is a statement about a physical observation family, not a claim of universal odd-count coverage.

For example at j=2, the identity and all-one matrices expose h_3 with coefficients 2 and 4. At j=3 the full matrix exposes h_4 with coefficient 36. The correspondence concerns binary matrices as seam data, not just a coincidence in family size.
