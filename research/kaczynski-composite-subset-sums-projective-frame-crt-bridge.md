# Composite-modulus subset sums with a shared projective frame

Standalone CRT reduction inspired by the prime-power additive-basis theorem and the question of composite modulus. The reduction is independent of the proof of the prime-power input.

Let A≥2 and B≥2 be coprime integers, B a prime power. A block of A bases of (Z/(AB))^n is called A-aligned if, after permuting each basis, their reductions modulo A lie on a common ordered basis of Z_A^n: the i-th column of every basis is u_ji e_i for some unit u_ji modulo A. The same ordered frame need not be present modulo B. Signs, different unit scalars, and arbitrary B-frames are allowed.

**Bridge lemma.** A single A-aligned block contains an affine family of actual subset sums whose A-image is constant and whose B-image is a translate of the subset sums of a B-basis. The B-basis and the A-image are selected once, independently of the target.

Proof. Work in one column group i. It contains A vectors v_j, with A-coefficients u_j all units. Let the allowed difference family consist of all pairs of subsets of this column group whose A-coefficient sums agree, read as signed B-differences. In the field of characteristic p dividing B, these differences span every v_j's B-reduction. Indeed let a field-linear functional annihilate every such difference and write w_j for its value on v_j. It defines a well-defined function f:Z_A→F_p by assigning to a residue the sum of w_j over any subset giving that residue. It is defined everywhere: the A−1 other units besides any fixed j have all residues as subset sums. To see this, each unit addition increases the subset sum set by at least one until it is full, since a nonempty proper set cannot be invariant under translation by a generator. Therefore for every c∈Z_A, using a subset avoiding j gives
    f(c+u_j)=f(c)+w_j.
Iterating A times yields A w_j=0, hence w_j=0 since gcd(A,p)=1. This is true for every j, so the annihilator of the difference span kills all column vectors. The reverse containment is clear.

For each coordinate i, its difference family therefore spans the i-th column of the first B-basis modulo p. By multilinearity of the determinant, choose one actual difference per column group giving a nonzero determinant over F_p. These differences are a basis over Z_B. Record the two subset options realizing each chosen difference, with matching A-residue. Choices can be made independently across the n disjoint column groups. Their common A-value is fixed; their B-values are a fixed translation plus all subset sums of the chosen B-basis. This proves the lemma without a matroid oracle.

The use of A bases per block is genuinely sharp for this two-option freezing architecture in general. With fewer than A identically reduced columns on both shores, all A coefficient units equal 1, any two subsets with the same A-value must have the same cardinality, so their B-sums are equal; no nonzero B-direction can be obtained.

## Composite subset-sum theorem, coherent and bounded-frame case

Suppose any c(B) bases of Z_B^n have full subset-sum coverage. Then any A-aligned family of
    A c(B) + A−1
bases modulo AB has full coverage, uniformly in n. Split the first A c(B) bases into c(B) blocks. Apply the bridge to each, which fixes their total A-image. Use the reserved A−1 aligned bases to supply the unique missing A-target, one coordinate at a time by the cyclic unit argument. This yields a determined B-offset. The union of c(B) derived B-bases supplies the remaining B-target by its subset sums. Thus one actual selection, not separate CRT choices, realizes the original target.

Using the prime-power input c(B)≤2(B−1) yields 2A(B−1)+A−1 bases. For B=2, c(2)=1 by elementary binary linear algebra, so only 2A−1 are required. For modulus 6, e.g., A=2,B=3 gives 9 bases aligned modulo 2; A=3,B=2 gives 5 aligned modulo 3 projective bases. A can itself be composite. These are uniform in ambient dimension, but the alignment hypothesis is important: this does not solve the arbitrary composite basis problem.

If A is a prime power and the available bases have at most T different projective frames modulo A (frames can be unrelated), group A at a time within each frame. Reserve c(A) arbitrary bases first and apply the prime-power theorem there. At most (A−1)T bases remain unmatched, so
    A c(B)+(A−1)T+c(A)
bases suffice. The per-block frozen A-values can differ but they are determined before the reserve selection. This proves a uniform bound for bounded frame diversity rather than making the full CRT claim.

## Mixed erasure extension

Assume the prime-power outside-subgroup criterion: a bank with ≥2(B−1)codim W−1 members outside every proper subspace W of the rank-n residue module (or the corresponding Davenport bound for subgroups) is an additive basis. For at most t announced missing physical vectors in the aligned AB family, take
    A[2(B−1)+max(0,t−1)]+A−1+t
bases. Each damaged column group spoils at most one derived B-direction, not the whole block: construct the full B-basis using the named original rows, then omit that coordinate's option when a physical vector is absent and choose the empty subset there. This changes the known A and B offsets, not the intact chosen directions. At most t derived B-vectors are deleted. The number of B-bases ensures the criterion still holds after those deletions, since (2(B−1)+t−1)codim−t≥2(B−1)codim−1 for t≥1. The A−1+t reserve has at least A−1 intact unit coefficients in every coordinate, so can repair the frozen A-value. This preserves one global erasure budget across both shores. The omitted original vectors must be named (announced erasures), not adversarially concealed.

## Exact finite replay
For A,p pairs (2,3),(3,2),(4,3),(5,3),(6,5),(8,3), dimensions 2,3,4 and 40 deterministic mixes each, I enumerated each column group's 2^A subsets, computed all B-differences within each A-residue, checked their rank equals the original column span, and selected independent directions by exact elimination. All 720 blocks passed. The theorem itself is the finite functional argument and multilinear determinant, not the sample.

## Transfer
This isolates the seam needed in a composite modulus: *same residue through two physical subsets*, with their hidden difference spanning the other shore. The original additive basis theorem's reallocation of factors between levels is complementary to this per-column repair. It simultaneously fixes the p-frame while retaining the q-basis, rather than combining two independently chosen subset sums.

Archive analogies: [factorwise phase recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/factorwise-power-recovery/README.md), [signed pair population exchange](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/signed-pair-population-exchange/README.md), [Gauss cyclic mixed Smith and phase conflict](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-cyclic-smith-cross-place-phase-conflict-coloring.md). In a tournament arc bank, the same tree incidence frame modulo A can be signed differently without disrupting the repair. Different tree incidence frames must be handled as different projective frame types. For absolute local-to-global comparisons this is a concrete common-witness construction, not a general arithmetic-shtuka existence or Chan–Pak proof.