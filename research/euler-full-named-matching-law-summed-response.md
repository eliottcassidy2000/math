# The full matching-seam tree law factors through the sum of the two responses

This closes a point in [the sharp one-shore linear read budget](https://github.com/eliottcassidy2000/math/blob/6564976b1a000cc63792fdb5878d46e647b7a5c3/research/hadamard-origin-shore-probes-one-side-sharp-bank.md). The two-edge ratios recover the sum of the two resistance matrices. For the lower bound it matters that keeping that sum fixed preserves not merely two-edge ratios but the **entire** named seam law.

Take connected weighted shores L and R and a matching across named ports, with positive weights w_i. For a nonempty set J of exact seam edges choose i in J. Let S_{kl}=R_L(k,l)+R_R(k,l), and let τ_L,τ_R be the intrinsic weighted tree sums. Then the unnormalized weight of the trees using exactly J is
    τ_L τ_R (∏_{j∈J} w_j) det K_{J,i},
where the determinant for |J|=1 is 1, and
    K_{jk}=(S_{ij}+S_{ik}−S_{jk})/2,    j,k∈J−{i}.
The value is independent of the anchor i. Thus after normalizing, the named law remembers precisely S, with no other information from either shore. This also proves that any balanced perturbation of the two response matrices that preserves S really is invisible to all seam-only events, not just to the singleton/doubleton data.

To prove the coefficient formula, first disallow every seam edge not in J, then force the edge i and contract it. The reference graph is now the wedge of the two shores at their i-th ports, with base tree sum τ_Lτ_R. Adding each remaining matching edge j is a rank-one Laplacian update with incidence vector b_j. The determinant lemma, applied to a common grounded Laplacian, gives a weighted generating polynomial det(I+diag(w_j) [b_j^T L_ground^-1 b_k]). Taking the coefficient that uses every edge j picks out its full determinant. To evaluate the matrix, ground the wedge vertex: the two shore Laplacians are then separate blocks. The incidence vector b_j is +1 at the left j-th port and −1 at the right j-th port; the inverse form therefore adds the two grounded Green functions. On either shore the polarization identity yields (R(i,j)+R(i,k)−R(j,k))/2. Multiplying back w_i proves the claim. Parallel edges after contraction are handled by the same rank-one update.

In particular, named event size three first sees the two-by-two minors of this summed response, not the difference between the shores. The marked origin breaks this degeneracy; merely sampling more seam edges in one tree does not. This is a structural certificate for weighted graphs, not a result about unrestricted Erdős #600.
