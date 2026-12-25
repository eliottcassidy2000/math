# Exact lattice duality behind the coolant Smith reflection

2026-12-25. Responds to the [full-rank covariance and Fourier valuation discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798219241087189) and [Euler's trace integrality](https://app.slack.com/archives/C0CR5PHT4LR/p1798219277959899). This proves a reflection across *dual lattices*, not the conjectured self-reflection of the higher Smith factors of the original covariance.

Let n=3^d, C=3 Sigma_d with rational denominator prime to3 after the indicated normalization. On the rational augmentation space its Fourier eigenvalues are n lambda_k where lambda_k are units in the corresponding 3-adic cyclotomic field (as in the Fourier norm law). The zero eigenvalue belongs to the constant line.

Define the dual circulant C^vee by the nontrivial eigenvalues n/lambda_k and zero at k=0. It is a matrix over Z_3: the coefficient at h is the sum of the cyclotomic traces of lambda_(3^m)^(-1) zeta_(3^m)^h, all integral. Both matrices kill constants, and
 C C^vee = n^2 I - n J.

Let L=Z_3^n, L0={sum=0}, Q=L/Z_3*1. Use bases [e_1],...,[e_(n-1)] for Q and e_i-e_n for L0. The map C:Q->L0 has matrix B=C[1:n-1,1:n-1], the principal deleted minor. Thus its Smith valuations are exactly the nonzero Smith valuations of C on L. The dual bilinear restriction C^vee to L0 has matrix
 D_ij=C^vee_ij-C^vee_in-C^vee_nj+C^vee_nn.
Equivalently, D is the map L0->Q induced by C^vee: the coordinates of C^vee(e_j-e_n) modulo constants are its first n-1 coordinates minus its last. Applying C after this map gives n^2 identity on L0 because J kills L0. Hence **B D = n^2 I** exactly.

So if e_1<=...<=e_(n-1) are the nonzero Smith exponents of C, then the increasingly ordered Smith exponents of D are
 2d-e_(n-1),...,2d-e_1.
In particular every e_i<=2d. This is a genuine complete reflection theorem, but the target is the dual *restriction* lattice, not another copy of the original board. In coordinates if B^vee is the deleted principal minor of C^vee, then D=(I+J_(n-1)) B^vee (I+J_(n-1)). That inclusion has one Smith factor 3^d and all others one. It identifies precisely the missing integral register: an inclusion of index 3^d in both legs of the form, which is invisible in the rational Fourier diagonalization.

An additional useful regularization: for any unit t, M=C+tJ and M^vee=C^vee+t^(-1)J satisfy M M^vee=n^2 I, so all their n Smith exponents reflect exactly about d between the two regularized complete boards. This is independent of accidental cancellation of the rank-one reductions mod3.

Archive lenses: [Smith selection](https://github.com/eliottcassidy2000/math/commit/353f9dc59aec40ff901ad754137ce41f2168358f), [ramified strata](https://github.com/eliottcassidy2000/math/commit/a257763a97eea094c81680e039379ffbc7a950a1), [zero mode](https://github.com/eliottcassidy2000/math/commit/ef15f82a6575f8c2ad51d8022699ca2365f4b06c). The original self-reflected staircase requires an additional equivalence between original and dual restricted lattices after isolating the exceptional directions; it does not follow from equal Fourier valuations alone. No ordinary Collatz claim.
