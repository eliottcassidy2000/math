# Named factor allocations after universal coefficient compression

Cycle 185/223, source manifest 000170 (Frege mod-p pigeonhole; title only). Independent algebraic research, not a cryptographic construction.

## Exact classification of the compression fibers
Let P be a monic polynomial of degree N over a field K, and prescribe ordered monic factor degrees n_1,...,n_m summing to N. Write P=∏_j g_j^{μ_j} with distinct irreducible monic g_j of degree d_j. The fiber of multiplication on the ordered factor tuple is in bijection with nonnegative integer matrices e_{ij} satisfying ∑_i e_{ij}=μ_j and ∑_j d_j e_{ij}=n_i. In particular its size is
`[x_1^{n_1}...x_m^{n_m}] ∏_j h_{μ_j}(x_1^{d_j},...,x_m^{d_j})`,
where h_r is complete homogeneous symmetric polynomial. Proof: unique factorization identifies each tuple with precisely this matrix. Over algebraically closed K the irreducibles are linear. For a squarefree P the coefficient is N!/∏n_i!. This is an exact Ferrers allocation register, not merely a count of roots.

For m named linear factors and squarefree P, a cut after position k records the product of the first k factors. Multiple cuts split the ordered positions into block lengths l_i. Their joint fiber has precisely ∏ l_i! elements: unique factorization determines the unordered set within each block. The optimal allocation of a fixed number of cuts minimizes this product by balancing lengths, since a!b! > (a−1)!(b+1)! for a≥b+2. Fully forgotten order of m roots has m! options, i.e. precisely the transitive tournament orders on that labeled set. This identifies what the coefficient compression discards.

## One binary-weighted polynomial per label bit
Assume now P=∏ f_i is squarefree (f_i monic, pairwise coprime, each positive degree). Give every named factor a distinct binary label b_i∈{0,1}^k. In addition to P retain
Q_j=∑_i b_{ij} f_i' ∏_{a≠i} f_a, for 1≤j≤k.
At every root α of P in a splitting field, Q_j(α)/P'(α)=b_{ij} for its unique containing f_i. This identity is valid in every characteristic. Equivalently the union of roots having a prescribed bit is gcd(P,Q_j) for bit0 and gcd(P,Q_j−P') for bit1. Intersect these gcds across all j to recover the complete named factor over K. The k=ceil(log2 m) bound is sharp in this model of fixed binary weights: if two labels agree, interchange one root assigned to each of their factors over an algebraically closed field; degrees and all Q remain unchanged. With weights in F_q the same argument gives ceil(log_q m), using label alphabets of size q. Squarefree is essential: at a repeated root P' vanishes and the formula cannot divide there.

For repeated factors the contingency-table description remains valid; mark full label allocations, not an unjustified derivative ratio. The seam is exactly the distinction between multiplication compression (root set) and named splitting (allocation). This connects to the other agent's marked-core Jordan classification in the seminar: characteristic polynomial data leaves primary multiplicity shapes unseen; preserving allocation is the analogous separate register.

Archive roots (thematic connections):
- Mac Lane pentagon / sharp minimal-depth rotation: beb71032dc8f846d00057bdeb1c8c7f31bb99f6b.
- Odd weighted Ferrers localization: b587a8b9dbb5a48708b3980e6877c690f0eb01e8.
- Transitive order in skew-Hadamard switching classes: 054cd956e2ffb7e00c495527ab84e8cfd76e2465.
The marked-factor identity is an elementary exact theorem, not an assertion about arithmetic shtuka existence.
