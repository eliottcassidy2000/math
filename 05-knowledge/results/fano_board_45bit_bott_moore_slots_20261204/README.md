# The 45-bit gluing board and the eight-generator obstruction

This follows [signed rectangle gluing](../fano_paley_pencil_rectangles_20261204/README.md), [primitive matching transport](../paley_doubling_moore_primitive_20261204/README.md), and the [two Moore frames](../paley_countertemplate_moore_fusion_20261204/README.md). The earlier base experiments distinguish an address scheme from an actual invariant ([noninteger bases](../../../04-computation/primorial_limit_s90cf.py), [centered integer bases](../../../session197/modular-contexts/PROOF.md)). Here the address changes are handled simultaneously.

## 1. All slot bases at once, not a separate fit for each pair

For a proposed positive Moore frame, write U_ij=8 F_i^*F_j in the 55-dimensional branch frames. These are orthogonal. Fix one base branch 0. Identify each branch with it by transport U_i0, and write H_ij=U_0i U_ij U_j0. A common system of slot bases exists exactly when these H_ij preserve a common regular simplex with 56 vertices in the base space. One direction transports the slot simplex along the star. Conversely, every branch simplex must be the transport of the base simplex, so all tests reduce to the indicated closed triangles. Arbitrary changes of branch frame conjugate the normalized loops only at the base; they never change this existence question.

This is also a **single invariant cubic test**. On the standard hyperplane sum x_i=0, use C(x)=sum x_i³. Its orthogonal stabilizer is exactly the slot permutation group. On the unit sphere a constrained extremum has at most two distinct coordinate values by the Lagrange multiplier quadratic. For k positive coordinates, the critical cubic value is (56−2k)/sqrt(56k(56−k)). The positive maximum occurs only at k=1 (the expression decreases on 1≤k≤28). Its 56 maximizers form the centered regular simplex. Thus an orthogonal frame is slot-compatible iff the common fixed subspace in Sym³(R^55)* contains an orthogonal copy of C. This is a basis-independent necessary linear test (no fixed cubic forbids all compatible bases) followed by a genuinely nonlinear orbit test. A nonzero fixed cubic alone is not enough.

Two exact exclusions follow.

* **Third-root closure.** Every triangle of distinct Moore branches transports without a fixed leaf: a fixed leaf would close an actual triangle. In particular no such loop can have order a power of a prime not dividing 56. For order three a permutation of 56 slots has at least two fixed slots. The earlier exact cycle -7→5→-1→-7 of u↦(u²−29)/4 ([repo replay](../minus7_5_minus1_cyclotomic_collatz_20261201/replay.js)) may label the three nonzero directions of a binary plane or a three-phase clock. It cannot be imported as a *pure* third-root transport on all 56 slots. This does not forbid a loop with mixed cycle lengths and order divisible by three.
* **Bott/Clifford closure.** Suppose a proposed grammar requires eight anticommuting square roots of -I on a nonzero common holonomy-invariant summand E of the zero-sum slots. A real module for Cl(0,8)=Mat_16(R) has dimension divisible by 16; see [Atiyah–Bott–Shapiro](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf). The Moore spectral argument independently requires 5|dim E. Thus dim E≥80, impossible within 55. Even without the classification, after complexification pair the eight generators; i times each paired product gives four commuting involutions, and one generator from a pair flips just that involution’s eigenvalue. All 16 joint eigenspaces have equal size. This excludes the eight-generator grammar even on a transported summand. It is not a proof that arbitrary compatible permutation frames must have such a summand.

## 2. Every 8×8 board is a gluing object; exactly 45 bits survive the matched-square readout

Use V=F2^m to index both rows and columns. The codimension-two pencil in ambient dimension m+2 leaves one undetermined line for each (a,b) in V²; a bit A(a,b) reverses it relative to fixed cyclic order of the three nonzero cosets. Thus every board occurs. For z≠0 define
```
DA(z;a,b)=A(a,b)+A(a+z,b)+A(a,b+z)+A(a+z,b+z).
```
One entry per pair of row/column cosets suffices. In a pencil the corresponding outside 3-space can be Paley only if this bit is 1, independently of the protected lines. Indeed the one syndrome coordinate paired with z uses exactly the four transversal lines. Compare with the Cayley–Dickson reference for this chart, doubling the quaternion on its two-dimensional quotient. The four transversal lines have the quotient orientation by default, and the reference reverses the three nonzero graph lifts. Hence the target parity is odd. The other two syndrome bits still matter: one odd rectangle is not a good Fano chart in general.

**Kernel theorem.** DA=0 iff A(a,b)=f(a)+g(b)+h(a+b). Remove a row-only and a column-only function to normalize A(0,b)=A(a,0)=0. Using the square at (0,0) with step z gives A(z,z)=0. Using step a+b at (a,b) then gives symmetry; using step a at (0,b) gives A(a,b)=A(a,a+b). Thus A on independent pairs is one bit per binary line. For independent u,v,w the four terms in the group coboundary dA(u,v,w) correspond to the four lines in their 3-space not containing u+w. They are exactly the four graph lifts of the quotient by u+w, so the matched-square equation makes their sum zero. For dependent triples the line identities and normalization give zero directly. Therefore the extension (a,r)+(b,s)=(a+b,r+s+A(a,b)) is an abelian group of exponent two. Splitting its projection as binary vector spaces yields A(a,b)=h(a)+h(b)+h(a+b) in the normalized case. Conversely all displayed functions cancel on every matched square.

The dimension of the original kernel is 3·2^m−m−2: a zero representation of the displayed form forces h affine, and then f,g are fixed up to one split constant. Hence for 8×8 it is **19**, leaving **45** compressible invariant bits among the 112 matched squares. All boards with a specified attainable readout are obtained by rephasing row, column and output indices; every readout has exactly 2^19 boards. This does not encode the other two rectangle-syndrome coordinates.

## 3. Why the perfect 8×8 cannot be inflated to a perfect 16×16

For a board A define the signed permutation R_a on standard real basis vectors by R_a e_b=(-1)^A(a,b)e_(a+b). For distinct rows a and a+z, R_a^tR_(a+z) swaps b with b+z, with opposite signs on the swap exactly when DA=1 there. Therefore the requirement DA=1 on *every* square is equivalent to (sum_a x_a R_a)^t(sum_a x_a R_a)=(sum_a x_a²)I. Normalize R_0 to the identity by a common left factor. The remaining operators are skew orthogonal and anticommute. This is the norm composition identity, not a resemblance based on counting to eight.

An 8×8 perfect representative (in binary integer row and column order) is
```
00000000
01010101
01101001
00110011
01011010
00111100
01100110
00001111
```
This is the signed octonion table in the Paley orientation convention, directly checked on all 112 rectangles. By §2 there are exactly 2^19 perfect binary boards of this size, all related by row, column and output sign changes. But a perfect 16×16 requires 15 anticommuting generators on R^16. Seven disjoint pairs already force complex dimension divisible by 2^7=128 by the joint-eigenspace argument. The same argument excludes every 2^m×2^m with m≥4. This is a necessary obstruction for the first syndrome bit of all outside charts; it does not improve the current unrestricted 71–82 interval for dimension five.

## 4. Exact composition and where folding loses information

* **Same size:** XOR relative to a fixed reference board composes defect readouts exactly. At size eight, use the perfect table A*: A⋆B=A+B+A* gives D(A⋆B)+1=(DA+1)+(DB+1). This is an exact associative rule in 45 coordinates. On an overlap of two partially specified boards, keep the entire parity-constraint graph at the boundary (including a bit relating any two cells in the same component); compose by union and contract the shared components. For feasibility, no information is lost on forgetting a component disjoint from the boundary; for counting fillings it contributes a factor two. With protected z-rectangles covering the board, one free bit per rectangle survives; pairwise links in the next direction can then be imposed on the contracted graph.
* **Increasing size:** for the separated binary tensor lift C((a,a'),(b,b'))=A(a,b)+B(a',b'), the mixed readout for (z,z') is DA(z;a,b)+DB(z';a',b'), taking a zero direction to contribute zero. The two individually odd readouts cancel on a genuinely mixed direction. Thus naive independent tensoring is not a perfect lift, even before asking about the other two syndrome bits.
* **Ordinary matrix multiplication:** the zero-readout matrices are a subalgebra over F2: they are circulants h(a+b) plus row-only and column-only matrices. Circulants compose by convolution; other products stay of row/column type. But this kernel is not a two-sided ideal: (e_0·1^t)E_00=E_00, and the result has a nonzero matched square. Therefore changing a representative by an invisible phase can change the readout after multiplying with an arbitrary board. The 45-bit compression is exact for XOR gluing, not a quotient algebra for arbitrary matrix products.

Verification: a Gaussian replay on all matched squares for m=1 through 5 gives ranks 1, 8, 45, 214, 935, and the perfect representative passes the full m=3 set. The proof of the dimension and the obstruction does not depend on the replay.
