# Every lost one-step collision sector lives on the Lucas word

2026-12-11. Euler's Schur decomposition and [Hadamard's multi-track histogram](hadamard_rule30_higher_collision_histogram_pressure_20261211.md) leave a signed correction when moving from the histogram trace to the ordered trace. At **one ternary backward step** the complete correction has a closed formula at every integer moment order k and every width n. The histogram forgets no labeled trace on any marked word; all loss is concentrated on all-2.

Write phi=(1+sqrt(5))/2, psi=-1/phi, and let H_k(n) be the histogram (symmetric-power) transfer trace, O_k(n) the ordered k-track transfer trace. Then

    O_k(n)-H_k(n) =
      (phi^n+psi^n)^k - sum_(j=0)^k phi^((k-j)n) psi^(jn)
      = sum_(j=1)^(k-1) [C(k,j)-1] phi^((k-j)n) psi^(jn).    (1)

For k=2 it is exactly (-1)^n. For fixed k>=3 the leading signed term is (k-1)(-1)^n phi^((k-2)n), with remainder O_k(phi^((k-4)n)); in particular the difference has that sign for all sufficiently large n. The unordered histogram closure and ordered trace can differ even in sign-corrected directions, but the entire difference here has only the one homogeneous source.

**Proof.** For one trit step the two-state matrices, using the ancestor's bit low, are

    B_0=[[1,1],[0,0]], B_1=[[0,0],[0,1]], B_2=[[1,1],[1,0]].

The first two have rank one, so every word containing a trit 0 or 1 has product B_w of rank at most one. If its trace equals a, its eigenvalue multiset is {a,0}, including a=0 and nilpotent cases. Its ordered contribution is a^k and its symmetric-power trace is also a^k. Equivalently every Schur functor with more than one row kills the word product.

The only remaining word is all-2, with eigenvalues phi^n and psi^n. The ordered trace is their sum to power k, and the symmetric trace is the complete homogeneous polynomial in the two eigenvalues, giving (1). More explicitly, for each partition (k-j,j), the missing Schur block over one step is simply

    S_(k-j,j)(B_2) = det(B_2)^j Sym^(k-2j)(B_2)

because the other letters have rank one. Its trace at width n is (-1)^(jn) times the two-eigenvalue homogeneous polynomial of degree k-2j. This explains why deeper steps can have a more complicated antisymmetric characteristic polynomial: the first two seam letters no longer both annihilate all nonsymmetric sectors.

An equivalent permutation test useful at other depths is
Tr[(B_w)^tensor k sigma]=product over cycles gamma of sigma of Tr(B_w^|gamma|). The latter is the fiber count of the repeated target word w^|gamma|. Thus twisted closure can be read on powers of a word without constructing a Schur basis; at depth one all such twists agree on every marked target, but deeper image tests need not.
