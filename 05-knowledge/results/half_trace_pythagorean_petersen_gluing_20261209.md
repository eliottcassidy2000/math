# The half trace, Pythagorean rail operators, and Petersen's four-bit gluing defect

December 9, 2026. This makes the user's mixed-direction observation explicit in the anticommuting comparison model, and realizes that model on Petersen's pentagon rails. It uses the previous [half-integer/parity and tangent-leg meshes](rh_quartic_mesh_nine_fourths_parity_20261208.md), [rooted Moore transition](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md), [Clifford/Petersen spin atlas](fermat_bott_doubling_gaussian_petersen_spin_20261209.md), and [gluing-first six-point model](base4_six_edge_atlas_gluing_obstruction_20261209.md).

## 1. Two lattice reductions and an integral trace that sees more

Use R=Z_2, 1 the identity matrix, and

    I=diag(1,−1),          J=[[0,1],[1,0]],
    L=R e_1+R e_2,        L'=R(e_1+e_2)+R(e_1−e_2).

The basis change C=[[1,1],[1,−1]] exchanges I and J, has determinant −2, and is not an integral change of basis of L. Both operators preserve both marked lattices. Put O=R[1,I,J,JI]⊂M_2(Q_2); the four displayed matrices form a basis, with I²=J²=1 and IJ=−JI. The special fiber is

    O/2O = F_2[x,y]/(x²,y²),       x=J−1, y=I−1.

On L/2L we have y=0 and x nonzero. On L'/2L we have x=0 and y nonzero. Together the two reduction maps have kernel exactly the line F_2 xy: in either representation the identity and the surviving nilpotent are independent. In particular W=(J−1)(I−1) is not in 2O. As a matrix in the first frame it is [[0,−2],[0,2]], so both representations of W can vanish after mod-2 reduction without any contradiction.

The normalized trace τ=tr/2 is integral on O and has values (1,0,0,0) on its displayed basis. In particular τ(W)=1, while raw tr(W)=2. More strongly, the pairing τ(UV) has Gram diag(1,1,1,−1) on this basis, hence is perfect over Z_2 even on reduction. It pairs the mixed invisible line with 1, rather than treating trace as a statistic obtained by summing the two visible reductions. This normalization is forced if one asks for the generic matrix trace scaled so that τ(1)=1.

There is an intrinsic distinction between the intersection of lattices and the correct algebra for this trace. Let H=End(L)∩End(L'). In the L matrix frame, H consists of integral matrices whose two row sums are congruent modulo 2 (it preserves the line (1,1) modulo 2). Then exactly

    O = { X∈H : tr X∈2R }.

The trace condition equates the diagonal entries mod 2, and the row-sum condition equates the off-diagonal entries as well. Conversely these congruences are precisely the conditions to expand in 1,I,J,JI using half sums and half differences. Thus O is not just some smaller algebra chosen to make a calculation work: it is **the maximal suborder of the two-lattice overlap on which the half trace is integral**, and it is self-dual for that trace. For instance W/2∈H but has odd raw trace, so it does not belong to O. The mixed line is the information carried by this extra index-two choice.

There is no unital endomorphism of O lifting squaring on its commutative special fiber. Over Q_2 such a map would be an automorphism of the simple matrix algebra, hence preserve matrix trace and the τ pairing. The perfect integral pairing then forces its determinant to be a 2-adic unit, hence its reduction would be invertible. But squaring kills x,y. This is a further reason to keep geometric Frobenius and the ramified comparison algebra separate; it does not prevent a base-semilinear transport of the two lattices.

## 2. A literal bridge from the even/odd clocks to the two legs

The clock of naturals adjoined with their halfway points is the additive monoid (1/2)N_0. It consists of just the integer and strict-half cosets: n/2 has phase n mod 2. This is not a declaration that every denominator is permitted or that these sets form a metric triangle. Its exact addition law is

    (m+ε/2)+(n+δ/2)
      = m+n+εδ + ((ε+δ) mod 2)/2,     ε,δ∈{0,1}.

In this comparison algebra the integer carry εδ is read *literally* by
τ((J^ε−1)(I^δ−1)). If either bit is zero the product is zero; if both are one it is W. Thus each leg alone reads its own bit but neither observes the carry of the pair. The half-step clock and the dyadic comparator have the same mixed obstruction, with no assertion that the full noncommutative multiplication law is clock addition.

There is also a genuine Pythagorean identity in the same algebra. For arbitrary a,b,

    (aI+bJ)² = (a²+b²)1.

The middle terms cancel by anticommutation, and τ reads the square of the hypotenuse. For the inherited tangent-leg family use a=2k−1, b=2k(k−1), c=b+1. Then a²+b²=c², a and c are odd, and b is divisible by four. The eigenprojectors of aI+bJ are (1±(aI+bJ)/c)/2. They are integral on L because (aI+bJ)/c reduces to the identity there. They are not integral on L' because the frame swap exchanges I and J and the operator reduces to the nonidentity swap. Saturating L' under those projectors gives L, since the index was two and the projectors preserve L. Swapping the two legs exchanges which lattice is split: now the projectors preserve L', and the projection closure of L is (1/2)L'. Indeed they preserve (1/2)L', an index-two superlattice of L, but not L. The forbidden half is a lattice question, not a failure of the squared norm. For instance k=2 gives the literal 3,4,5 triangle in this model.

## 3. The degree-two to degree-three Moore step supplies exactly the spoke operator

Use Petersen as GP(5,2): outer rail r_i has neighbors r_(i±1), inner rail s_i has neighbors s_(i±2), and the spoke joins r_i to s_i. Separately the two rails are five-cycles, the degree-two diameter-two Moore graph. The graph with the matching added is the degree-three diameter-two Moore graph. See [Hoffman–Singleton](https://doi.org/10.1142/9789812796936_0038) for the general context. The marked full vertex lattice is R^5⊕R^5. On the two-dimensional module constant on each rail, adjacency is 2·1+J, with J the spoke swap and I the sign of the chosen rail. Thus the same anticommutation now says that the added spoke changes the rail grading. Independent renumbering of the two rails would need the spokes to be transported too. The two-rail model is an actual equitable adjacency quotient, not a claim that every Moore graph has two such rails.

There is a separate integrality test on the other eight dimensions. Write M=R^5⊕R^5 and L_mix={(u,v):u≡v mod 2}, obtained by gluing the five pairs just as L' was in rank two. At mod 2, put D_1=S+S^(-1), D_2=S²+S^(-2) for the two rail adjacencies. Then D_1+D_2=J_all+Id over F_2, since the four nonzero shifts give every different site. Its kernel is the constant line and its image is the sum-zero hyperplane. The full adjacency sends an equal pair (x,x) to an equal pair exactly when (D_1+D_2)x=0. Therefore the **largest adjacency-stable lattice contained in L_mix** is

    L_- = { (u,v) : u≡v≡t·ones mod 2 for some t }.

It is stable because rail constants are stable mod 2. Conversely any stable sublattice of L_mix must lie in L_- by applying adjacency once. The **smallest adjacency-stable superlattice containing L_mix** is

    L_+ = { (u,v) : sum u ≡ sum v mod 2 }.

Indeed modulo 2 it is exactly diag(F_2^5) + A diag(F_2^5); the sum parity condition is stable since the rail adjacencies have degree two and the spokes swap total parities. Both inclusions L_-⊂L_mix⊂L_+ have quotient (F_2)^4. These bounds are also stable under I and J: I is identity mod 2 and J swaps the rails. This identifies the precise cost of going from the constant-rail comparison to the full degree-three graph, without pretending the local two-dimensional normalization captures it all. The two quotients pair perfectly via the mod-2 dot product, since the equal-pair space is its own orthogonal complement and the outer bounds are mutual orthogonal complements there.

## 4. Use as an absolute-overlap test

At 2 the comparison data must specify the allowed overlap suborder *and* the normalized duality. The intersection H is too large for half trace and the pair of reductions is too small to recover the trace on O. The mixed carry and the perfect pairing give independent detectors: one certifies the missing multiplication direction, the other certifies the normalization. The Petersen stable envelopes show how to repeat the test when a larger operator (not merely the visible two modes) must be transported. These examples do not construct an absolute shtuka. They do give specific failures to rule out before attempting a global estimate: normalizing the trace after forgetting the overlap order, or transporting spectral quotients while dropping the correction on their surrounding integral lattices.
