# Cyclic-triangle parity: exact spectral support, marked fiber variation and physical read cost

Let x∈F2^E with E=binom(n,2) be the binary arc board relative to the transitive tournament order 1<...<n. Let f(x) be the parity of the number of cyclic triples. This is an exact finite Boolean/influence example, not a claim about security or a protocol.

## Vertex-parity factorization
For i<j<k the cycle indicator as an F2 polynomial is
    x_ij x_jk + x_ik + x_ij x_ik + x_ik x_jk.
Let B be the ordinary unsigned vertex-edge incidence matrix over F2 and let z=Bx be the even vertex-degree-parity vector of the selected edge set. Summing the linear terms gives ∑_edges (j−i−1)x_ij = ∑_v v z_v + |x| mod 2. The quadratic terms count all pairs of incident selected edges; their sum is ∑_v binom(deg_x(v),2) ≡ |x|−|z|/2 mod2. Thus
    f(x)=|z|/2+∑_(v odd) z_v mod2.
This exactly factors the triangle parity through its marked even vertex boundary.

The polar form is B^T B. Its radical is B^(-1)(span(1)), with rank r=n−1 for odd n and n−2 for even n. The function vanishes on the radical: z=0 gives zero, and if n even, z=1 gives n/2+n/2=0. So it is constant on radical cosets, but on no larger translation subspace.

The even z vectors are uniformly distributed for uniform edge x. Hence the mean of (-1)^f is
    Re[(1−i)^ceil(n/2)(1+i)^floor(n/2)] / 2^(n−1)
      = 2^(−floor((n−1)/2)).
(The real part automatically selects even z.) The number of odd cyclic-triangle boards is consequently 2^(E−1)(1−2^(−floor((n−1)/2))). At n=3,4,5,6 the exact counts are 2,16,384,12288.

## Every spectral coordinate and the exact marked-observation cost

For a quadratic sign, squaring the Fourier coefficient at w and summing over a difference h gives
    |hat g(w)|² = 2^(−E)∑_(h in radical) (-1)^(f(h)+w·h),
where g=(-1)^f; this follows by averaging the polar form in x. Here f(h)=0 on the radical. The spectral sample is therefore UNIFORM on im(B^T B): the cuts of even vertex sets. For odd n these are all cuts (one of a set and complement has even size), and for even n just the even-set cuts. There are 2^r spectral samples, all equal mass. The entropy is exactly r bits, not of order E. Fast Walsh replay on every tournament through six vertices independently confirmed that support and the mean.

For Q⊂E, let c(Q) be the number of components (including isolated vertices) of the undirected graph of selected edges Q. Put delta=1 if n is even AND every component of Q has even size, and zero otherwise. Incidence image on Q is the vectors of even sum within each component. Its intersection with the constant line has dimension delta. Thus the rank of the Q-coordinate projection of the cut sample is
    n−c(Q)−delta.
The probability that a sampled cut touches Q is exactly
    J_Q = 1−2^(−[n−c(Q)−delta]).
This is the conditional spectral variance in the Q bits. It gives exact lossless spectral-sample recovery from named individual edge reads: on odd n a spanning tree (n−1 reads), on even n a spanning forest of two ODD components (n−2 reads). For even n a forest of two even components misses precisely one additional bit despite having the same size and component count. The entropy lower bound makes the read numbers optimal.

The parity function itself is also computable by exactly r arbitrary linear XOR reads: choose a basis of the row space of B^T B. Conversely if a fixed bank determines f, its kernel consists of translation symmetries of f, hence lies in the radical, requiring at least r reads.

## Physical variation under a free set of arc bits

Define I_Q as the fraction of fixed outside-Q assignments for which the resulting Q-fiber is nonconstant. It is distinct from J_Q. For n≥3:
- if Q has two incident edges, I_Q=1, since their quadratic interaction has nonzero coefficient on every outside fiber;
- if Q is a matching of m edges, the fiber is affine, so it is nonconstant unless its linear coefficient vector vanishes. The gradient rank is m unless Q is a perfect matching on even n, when it is m−1. The outside graph K_n\Q is connected; a combination of rows vanishes outside iff the associated endpoint indicator is constant. The exceptional perfect-matching equation is consistent because its all-ones vector is in the radical and f vanishes there.
Thus for matching Q, I_Q=J_Q=1−2^{-m} except for perfect matching, where both equal 1−2^{-(m−1)}. For any incident pair I_Q=1 whereas J_Q<1. This exact difference explains why blindly equating spectral intersection with physical fiber variation loses a joint direction. At K4 a perfect matching of two free arcs has variation 1/2, while two incident free arcs have variation 1.

For the p-option extension over odd F_p, take the identical cyclic-triple multilinear polynomial (with integer signs), and allow each arc variable to take all p field values uniformly. The off-diagonal quadratic coupling is minus the oriented incidence Gram matrix. On a matching the gradient rows restricted to free complement columns are independent: a relation makes the associated oriented vertex vector constant on the connected complement, but each pair has opposing entries and 2 is invertible, so all coefficients vanish. Hence matching variation is 1−p^(−m), even for a perfect matching; any incident pair makes the fiber nonconstant and all p output values are present (vary the two bits with nonzero bilinear coefficient). This is a genuine characteristic-two perfect-matching defect, not an assertion about tournaments with arbitrary nonbinary arcs.

## Physical pair/singleton read cost: exact packing dictionary

Restrict a fixed binary linear bank to singleton reads and XORs of two distinct arc variables. Regard arc variables as vertices of the read-constraint graph. Its homogeneous kernel consists of vectors constant on each unpinned connected component of that graph; a component with a singleton read contributes no kernel. Thus the bank determines f iff the support of every unpinned component is a nonempty radical edge set: an even-degree subgraph, or (only when n even) a graph with every vertex of odd degree. Conversely each disjoint such block can be made a free common bit by joining its variables with a tree of pair reads; pin all leftover edges. Consequently the exact pair/singleton read optimum is
    E − (maximum number of edge-disjoint nonempty radical blocks).
This is a standard combinatorial packing optimization, not the same as r arbitrary linear reads.

For odd n each block costs ≥3 edges. Whenever K_n has a triangle decomposition, E/3 blocks attain the upper bound, hence cost 2E/3. Explicit infinite families need no existence theorem: n=3^d from affine F3-lines and n=2^d−1 from nonzero F2-vectors with triples {x,y,x+y}. For even n≥6, any all-odd block uses ≥n/2 edges and every even block ≥3. If no all-odd block, the remaining pinned edge set is all-odd and costs at least n/2, giving ≤(E−n/2)/3 blocks. If k≥1 all-odd blocks, the total is ≤E/3+k(1−n/6)≤1+(E−n/2)/3. This upper bound is attained on every n=2^d−2, d≥3, by deleting one point of the binary Steiner triangle decomposition: the triangles containing it give one perfect matching on the other points, and all remaining edges are partitioned into triangles. Thus the exact optimum there is E−1−n(n−2)/6. At n=4 three disjoint perfect matchings partition the six edges, with blocks of size two; pair read cost exactly three, whereas arbitrary XOR cost exactly two. These examples give an actual 3+1/triangular versus matching geometry for the same function.

No claim about all remaining n is needed; their exact fixed pair cost is equivalent to the above explicit radical-block packing problem. The spectral width, the physical fiber variation, and the physical reconstruction tariff are three different quantities with the same named cut carrier.

Archive transfer: rooted cut charge and the even/odd tournament defect are made concrete by the even-set Walsh support; the 3→5 all-prime unit orientation work is complementary to the characteristic-two perfect-matching anomaly. The calculation is a pure combinatorial stability/readout theorem.
