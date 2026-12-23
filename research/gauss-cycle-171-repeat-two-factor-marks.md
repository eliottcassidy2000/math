# Multiplicity-two named polynomial factors: exact cube-sum marks
Cycle 186/223, manifest 000171 (bounded-depth Frege CNF, title only). Independent finite-field/combinatorial algebra.

Let P=∏_{i=1}^m f_i over arbitrary K (monic), and suppose every irreducible g has valuation v_g(P)≤2. For a fixed binary label c_i∈{0,1}^k, record R_j=∏_{i:c_{ij}=1} f_i, along with P. Then v_g(R_j)=∑ c_{ij}v_g(f_i), an **integer** not a field-characteristic residue. Recover each allocation exactly iff unordered pairs of labels (including repetition) have distinct coordinatewise integer sums, and labels distinct. Necessity for a universal factor bank follows by considering a single linear g (allow arbitrary factor degrees); sufficiency follows by unique factorization. Unlike the previous derivative receipt, this works on repeated roots in every characteristic.

## Uniform construction
Take s=ceil(log₂m) and label distinct a∈F_{2^s} by the 2s bits of (a,a³) in any fixed basis. Suppose two pairs give the same integer sum; their XORs give a+b=u+v=t and a³+b³=u³+v³. If t≠0 then in characteristic2, a³+b³=t³+ab t, so ab=uv, and both unordered pairs solve X²+tX+ab. If t=0 the first pair and second are each repeated, and integer bit sums 2c_a identify a directly. This is an exact 2s upper bound.

## Entropy lower bound
Choose independent uniform indices A,B; the unordered multiplicity pair has entropy 2 log₂m−(1−1/m), because the ordered pair has one bit of orientation unless A=B. Its integer sum of each binary coordinate is Bin(2,p), with entropy at most 3/2 (derivative or concavity plus symmetry; see direct formula H(Bin(2,p))=2h₂(p)−2p(1−p), maximum at 1/2 since h₂''≤−4/ln2). Subadditivity implies
k ≥ ceil((2 log₂m−1+1/m)/(3/2)).
Thus squarefree requires log₂m bits; repeat-two requires asymptotically at least 4/3 log₂m and at most 2 log₂m. This bound counts valuation vectors, rather than confusing the three possible symbols per coordinate with equal probabilities.

Archive roots: golden product carries 20663e2992b9aad6adcf28c05edf21565f149b39; weighted Haar/Sidon thresholds ac31c1bc5ca3ff30edb13e825ef4f96166a6fb68; A000568 prime-double bit planes and Gilbreath carries ea43fe1be38c17df08b1521471553a94bb7567e7. Peer connection: the marked primary Jordan partition register distinguishes multiple blocks at the same irreducible, while the present record distinguishes allocations at multiplicity two. This is a pure polynomial-factor gluing theorem, not a theorem about primality or a cryptographic method.
