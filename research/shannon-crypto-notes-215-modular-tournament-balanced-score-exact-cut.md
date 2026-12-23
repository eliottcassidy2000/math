# Exact modular tournament score lifting, strong-cut threshold and heterogeneous cut credits

## Reading source 000215

[Modulo orientations from networks](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks) chooses conductances to realize fractional spanning-tree marginals, minimizes electrical energy in a boundary-lattice coset, and bounds each edge current by half its leverage score. Partition inequalities are necessary and sufficient for a box of currents to cover every boundary modulo 1. Integral-boundary rounding along cycles preserves the boundary. The odd-cut improvement splits off safe pairs, contracts a densest regular subgraph, and glues back using the interval theorem. The same least-energy argument gives zonotope covering by a base-polytope width vector. Read all mathematical TeX sections intro, idea, intervals, rounding, odd cuts, sharpness, zonotopes and example; formal build not rerun. We now specialize to the complete graph to obtain an exact *discrete* score staircase, sharper than the general fractional universal boundary criterion.

## Balanced lifts: full finite decision theorem

Let n>=2, m>=1, j>=0 integers. A prescribed labelled residue vector a in (Z/m)^n must have sum congruent to E=n(n-1)/2. Let a balanced lift be an integer vector d with d_i≡a_i mod m, sum d_i=E, and max d_i−min d_i<=m.

Such a lift always exists: pick any sum-correct lift, repeatedly move m from a largest coordinate to a smallest whenever their difference exceeds m. This strictly lowers the sum of squares by 2m(gap−m), so terminates. Each step is a Robin-Hood move and decreases majorization. All balanced lifts for a fixed residue vector have the same sorted multiset. Indeed, if d' differs from d, some coordinates increase and some decrease by nonzero multiples of m. Comparing any increasing coordinate i to any decreasing coordinate k gives d'_i−d'_k>=−m+2m=m. Equality is required by the balanced range bound. Thus precisely m is moved between old opposite extremes, which are exchanged; the changes pair off.

The following is necessary and sufficient for a tournament on these labels with the prescribed residues and at least j arcs leaving and entering *every* nontrivial vertex subset:

    sum of k smallest entries of d >= binom(k,2)+j  for k=1,...,n−1.

The k=n equality is already imposed. Necessity for any lift follows from counting edges inside the marked subset; the balanced lift is majorization-minimal, so its sums of smallest entries are at least those of every other lift. Sufficiency: with j>=0 these are Landau score inequalities. For completeness, assign each unordered pair to its chosen endpoint (tail) with exact demands d_i by an integral bipartite flow. The lower bounds sum_{i in S} d_i>=binom(|S|,2) and total E are the Hall cut conditions, and k=1,n−1 guarantee nonnegative demands bounded by n−1. The resulting orientation has precisely d. Then every directed cut is counted exactly by sum_{i in S}d_i−binom(|S|,2); the inequalities enforce the requested j in both directions. This is an exact constructive solver and gives the largest possible j for any prescribed residue vector, not just the worst vector. Negative entries may occur in a balanced lift at small n; the same test correctly rejects them.

## Sharp all-residue threshold

For m>=3 and n>=2, every compatible residue vector is realizable iff n>=2m−1. For n>=2m−1 the greatest universally guaranteed cut multiplicity is

    J(n,m)=floor((n−2m+1)/2).

Equivalently, for j>=1, all compatible vectors admit a j-arc-strong tournament iff n>=2m+2j−1. The m=2, j=0 threshold is n=2, and m=1 is trivial for residue feasibility. The formula for J and positive j holds as well for m>=2 in its stated range n>=2m−1.

Proof. For n>=2m, every balanced lift satisfies, writing p_k for the sum of its k smallest entries,

    p_k >= k(n−1)/2 − m k(n−k)/n.

This follows by bounding the difference of the two shore averages by m. Thus p_k−binom(k,2)>=k(n−k)(n−2m)/(2n). For n=2m+2J its minimum over k is J(1−1/n), and for n=2m+2J−1 it is (J−1/2)(1−1/n). Integrality makes the required lower bound J in either case (in the latter case apply only for n>=2m, J>=1).

At the exceptional odd boundary n=2m−1, use the integrality of the minimum r of the balanced lift, not a relaxed average. If r>=(k−1)/2 then p_k>=binom(k,2). Otherwise r<=(k−2)/2, since r and k are integers. Every coordinate is at most r+m. So

    p_k >= n(m−1)−(n−k)(m+(k−2)/2) = binom(k,2).

This proves universality exactly one vertex below the source's general strength criterion (tau(K_n)=n/2).

For n<2m−1 with m>=3: if n<m, choose a missing residue on one vertex and another coordinate to adjust the sum. For m<=n<=2m−3, put residue m−1 on n−1 vertices, adjust the last to the compatible sum, and note the demanded total is at least (n−1)(m−1)>E. Finally n=2m−2: put residue 0 on n−1 vertices and 3 mod m on the last. This is compatible since E≡3 mod m. If m=3 all four vertices would have degree 0 or 3, with at most one zero; their sum exceeds E=6. If m>=4, at most one of the n−1 zero-residue vertices has degree zero, so the sum is at least (n−2)m+3>E. The m=2 exception follows directly at n=2.

To exclude a universal cut guarantee J+1 at any n>=2m−1, set j=J+1 and r=j+m−1. Give n−1 vertices residue r and choose the final residue for sum compatibility. Under the desired cut guarantee every degree is >=j; hence the first n−1 degrees must be >=r, and the last >=j. Total at least nr−(m−1) is larger than E, because r−(n−1)/2>=1/2 and n/2>m−1. For n<2m−1 no universal feasibility for m>=3. For m=2,n=2 no strong orientation. This proves exact sharpness.

For n=2m−2, independent Landau enumeration shows missing sorted residue multisets counts 1,2,6,12,26 for m=3,...,7 respectively. These are finite checks, not a claimed formula. The complete canonical lift criterion applies at every order and can replace exponential orientation enumeration. At n<=6 exhaustive labeled tournament counts also confirmed the threshold: m=3,n4 gives 26/27 compatible residues; n5 gives 81/81; m=4,n6 gives 1012/1024. The two missing n6 multisets are 000003 and 111112.

## Heterogeneous graph credit, from source interval theorem

For any graph and named edge credits l_e,u_e>=0 with l_e+u_e<=1, take reversal intervals h_e∈[l_e,1−u_e]. If every vertex partition satisfies

    sum_{e crossing partition}(1−l_e−u_e) >= m(|P|−1),

then every compatible outdegree residue vector is attained by an orientation with every directed cut S containing at least ceil(sum_{e originally leaving S}u_e + sum_{e originally entering S}l_e) outgoing edges. Scale the intervals by 1/m, invoke source interval theorem, and round h to a 0/1 vector preserving its integer boundary. Directed cut count after reversal is exactly sum_{original exits}(1−h_e)+sum_{original entries}h_e. The marks are asymmetric and retained even though the residue feasibility condition uses only the sum of widths. This partition test is necessary and sufficient for the corresponding *continuous universal boundary* problem, not asserted necessary for discrete graph orientations (K_{2m−1} above gives a distinction).

For uniform l=u=eta, eta= (1−m/tau)/2 gives the guaranteed integer cut credit ceil(eta·|delta(S)|). On complete graphs the sharper integral staircase handles the half-step seam missed by the continuous covering radius.

## Three archived connections

- [Affine-offset active-rank bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-offset-bank-active-rank.md): the moving potential and named residue constrain legal translations. Our m-transfer is an exact coset-preserving energy reduction; unlike arbitrary offset menus it has a single canonical sorted outcome.
- [Consecutive unit translates and finite differences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/consecutive-unit-translates-integral-finite-difference.md): strict integrality at a short interval closes a defect invisible to coarse pair bounds. Here the minimum score r and half-integer cutoff yield exactly the 2m−1 threshold.
- [Catalan odd-hub lobe elimination](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-hub-lobe-elimination.md): preserve directed shore mass under rounding, not just modular residue; our heterogeneous credit reads the whole directed cut count after boundary-preserving cycle rounding. Related to source contraction with named residual charges, not an unrestricted #600 solution.

Peer score-upgrade staircase uses disjoint outgoing variables to guarantee distinct weighted sums. Here the staircase is a different exact problem: simultaneous modular score transport and cut connectivity. The balanced lift reads both minimum and maximum allowed scores, so the odd/even adjacent thresholds follow directly. 
