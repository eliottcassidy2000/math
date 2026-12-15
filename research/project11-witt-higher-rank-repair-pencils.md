# Higher-rank Witt repair: projective determinant budget and arbitrary rank loci

This extends [Cauchy's cyclic-quotient guarantee](https://github.com/eliottcassidy2000/math/blob/88717d5b0766bfbb1dcb267b192a5d09e48838cd/research/project11-wide-witt-common-repair-sharp-q-plus-one.md) and the [wide-bank dual-product test](https://github.com/eliottcassidy2000/math/blob/ea5d662a8886d7d5452e183149f2e429ac7c8807/research/project11-witt-wide-mark-banks-dual-product-stopping.md). Each assertion is at one unramified prime.

## Common repair with higher-generator quotients

Keep P=VA for one fixed A over a finite unramified truncation R_m with residue size q. For punctured V_i, let r_i be the number of generators of Q_i=P/(V_i A); ignore r_i=0. If every Q_i is individually repairable with one scalar and Σr_i≤q, then a single scalar repairs them all at every digit of the given truncation.

Indeed v repairs i iff the linear-in-v matrix of multiplication A/pA → Q_i/pQ_i has rank r_i, by Nakayama. Choose a maximal minor f_i not identically zero using one individual repair. The product f=Π f_i is a nonzero homogeneous polynomial of degree Σr_i in the residue coordinates of V/pV. A nonzero homogeneous polynomial of degree ≤q cannot vanish on all F_q points: if its degree is below q this follows by evaluation of a polynomial of individual degrees below q. At degree q, a polynomial vanishing everywhere can only have the form Σ c_j(X_j^q−X_j) (reduce modulo each X_j^q−X_j; only pure q-th powers need reduction). Homogeneity and q≥2 force every c_j=0. Thus some mark makes every chosen minor nonzero, and any lift succeeds. This is not a sharpness claim for simultaneous higher-rank omissions; q+1 cyclic failures are already sharp for the aggregate degree budget.

## Rank loci really occur in a normalized wide Witt chart

Given any finite bank of r-by-a matrices M₁,…,M_s over R_m whose joint columns span R_m^r, there is a single wide-bank normalized chart having punctured quotient of rank r in which the candidate mark Σ z_i v_i has exactly the multiplication matrix Σ z_i M_i on that quotient. In particular, even an individually repairable higher-rank quotient can have several disjoint projective failure directions rather than one forbidden subspace.

Choose an unramified degree d>2ar extension S/R, with θ lifting a residue generator. Put A₀=span(1,θ,…,θ^(a−1)) and B=span(1,θ^(2a),…,θ^(2a(r−1))) in S_m. The products A₀B occupy disjoint power intervals, so form a direct summand of rank ar. Pick a unit α in its trace annihilator: there is a nonzero residue annihilator, whose lift exists since the products extend to a basis. Set A=αA₀ and U=(AB)^⊥. Then 1∈U, rank U=d−ar>d/2, and A⊆AB because 1∈B. Choose any linear G whose trace adjoint image is exactly A; then G|U=0.

We have (UA)^⊥=B. Indeed the left side consists exactly of b with bA⊆AB. Cancel α; as 1∈A₀, b belongs to A₀B. Multiplying by θ^(a−1) shows only the first coefficient of each interval can survive: each later coefficient shifts into a gap, with neither overlap nor reduction across θ^d. Hence b∈B, and the reverse inclusion is immediate. This argument works over every truncation with no division by a nonunit.

For bases α_j of A and β_k of B take the quotient coordinates x↦(Tr(β_k x))_k; these identify S_m/(UA) with R_m^r. Multiplication by candidate v thus gives the matrix (Tr(vα_jβ_k))_(k,j). The α_jβ_k extend to a basis, so the perfect trace pairing makes the map to all r-by-a matrices surjective. Choose v_i matching M_i. Set V=U+span(v_i); the joint column assumption makes VA=S_m. Therefore the quotient for the punctured bank U and its repair matrices are exactly the specified ones. Linear relations between candidate matrices are allowed; the statement is about the image bank, not extra free coordinates if the matrices were dependent.

**Sharp loss for a single pencil.** Choose the diagonal r-by-r pencil with each diagonal entry a distinct homogeneous linear form in two variables. For r≤q, precisely r of the q+1 projective directions fail; with r=q, only one direction repairs, at every precision. For r=q+1 the same construction makes every direction fail, although two marks suffice (the joint columns span). In the binary degree-eleven replay, the pencil diag(x,y) gives kernel sizes 4,2,2,1 on the four residue marks. Nonzero failures are two lines, not a linear subspace of marks.

## Source and archive parallels

This realizes rank loci in comparisons at one prime, not in the original Lean source. To apply the determinant budget there, one needs the actual common module A and verified individual full-rank repairs; separately chosen charts do not provide them.

- [Hamilton-cycle chord necklaces](https://github.com/eliottcassidy2000/math/blob/109d8615a4791e8c6d23baf650754de7f11e7e57/05-knowledge/results/session103_words_necklaces_20261029/necklaces/FAITHFUL_CHORD_NECKLACES.md): a shared marked cycle is what makes row data faithful. Here the trace-paired power frame is what permits one common candidate.
- [Metagraph contact boundaries](https://github.com/eliottcassidy2000/math/blob/dedd569fe02e8c8e449ee9183ecde8d1149fa660/05-knowledge/hypotheses/HYP-9022-metagraph-isoperimetric-dimension.md): the adjacent structures have different boundary sizes even at the same bulk count. The pencil gives an exact count of bad projective boundary directions rather than a marginal rank estimate.
- [Source/sink staircase boundary stripping](https://github.com/eliottcassidy2000/math/blob/83ad66be0d84e132a8e54696b25556fa5bc820a5/05-knowledge/results/staircase_source_sink_s164.out): putting the edge of each packet in its own block is useful; here multiplying by one power strips every block of its nonfirst coefficients exactly. No claimed extension of the tournament recurrence.
