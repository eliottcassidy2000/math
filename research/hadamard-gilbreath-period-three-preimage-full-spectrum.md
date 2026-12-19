# Exact spectrum and primitive periods of the peak-free Ducci preimages

Start from the [plateau-walk description](https://github.com/eliottcassidy2000/abstract-structures/blob/5293bcdb120c8849eb60f689be3265940122705f/abstract-concepts/gilbreath-peak-free-ducci-period-three-preimage-walks.md): for height cap H, a fixed phase of (q,q,0)^k admits trace(A^k) peak-free parents on the marked 3k-ring. The walks have steps ±2q and loops at x≥q. This trace has an explicit spectrum, and primitive spatial periods have an exact inversion.

Split by residues 0≤r<2q and r≤H. Put m_r=1+floor((H−r)/(2q)). The rail is a path on m_r vertices with a loop at every vertex except its bottom vertex when r<q. Its m_r eigenvalues are:
- for r≥q: 1+2cos(πj/(m_r+1)), j=1,…,m_r;
- for r<q: 1+2cos(2πj/(2m_r+1)), j=1,…,m_r.

The interior eigenvectors solve the elementary sine recurrence. The full-loop rail imposes Dirichlet conditions one site outside both ends. The missing bottom loop instead requires the fictitious x_{−1}=−x_0 (so its apparent interior self-term is canceled); sin((i+1/2)θ) has this boundary, and the far-end zero imposes θ=2πj/(2m_r+1). The count is the sum of kth powers of the displayed eigenvalues.

Write H=2qm+s, 0≤s<2q. If H≥2q the maximal positive eigenvalue is λ>1:
- s<q: λ=1+2cos(2π/(2m+3)), with multiplicity s+1;
- s≥q: λ=1+2cos(π/(m+2)), with multiplicity s−q+1.

In the former case the longer but deficient rails beat the next-shorter full-loop rails by comparing the cosine denominators. In the latter case the full-loop rails of maximal length win strictly. All other eigenvalues have strictly smaller modulus (negative ones have modulus <1), so the same multiplicity times λ^k is the leading count. For q≤H<2q, only the H−q+1 loop states contribute, and for H<q the count is zero.

A parent’s least spatial period must be a multiple of 3, since its image has least period exactly 3. Thus on the marked 3k-ring the number with exact spatial period 3k is Σ_{d|k} μ(k/d) trace(A^d). For H≥2q this has the same exponential rate and leading prefactor as the unrestricted count: the largest proper divisor is at most k/2. If one counts parents up to spatial rotation among all three output phases, divide this primitive marked-phase count by k, since only rotations by multiples of 3 preserve the phase.

At H=2,q=1, the deficient two-state rail gives the two roots of x²−x−1, and the other rail contributes 1. This recovers Lucas(k)+1 and explains which heights contribute the exponential term. This is a first-preimage theorem for cyclic integer tapes, not an assertion about prime gaps.
