# A rectangular Gram draw authenticates and extracts its own basis

December 10, 2026. [Euler's square-sample certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796891103884879) recognizes a basis from Gram Smith data. It extends to rectangular frames: one can authenticate a single oversampled board and extract a Haar-distributed basis without ever seeing the frame itself. If columns arrive successively, the exact mean overhead above the dimension is less than two, uniformly in the prime.

Let A be a nondegenerate symmetric d×d integral matrix over Z_p, with Smith exponents a_1,…,a_d and maximum w. For X a Haar d×(d+r) frame keep only G=X^t A X, to the [sharp Gram depth](https://github.com/eliottcassidy2000/math/commit/9396092c4dc6f9c2df3ab41d39c2b1793fd3d553) w+1 at odd p and w+3 at 2. Accept iff the list mod p^(w+1) has exactly the d old exponents below the cutoff (the remaining r positions are zero invariant factors in the finite ring).

## Authentication and radical extraction

If X has rational rank less than d, G cannot have d finite Smith factors. Otherwise an integral Smith presentation writes X=U(D,0)V, with U,V unimodular and D a d×d diagonal matrix with entries powers of p. The nonzero block of G up to integral congruence is D U^t A U D. Its invariant exponents dominate those of A coordinatewise, by the square comparison, and its determinant valuation exceeds that of A by twice the sum of the exponents of D. If the truncated lists agree, all d actual exponents agree and hence D is unimodular. Conversely if X is onto, D is unimodular and G visibly has the required list. Thus acceptance is exactly surjectivity of X mod p.

On acceptance, the reduction modulo p of ker(G mod p^(w+1)) is precisely ker(X mod p). In one direction X^t is split injective at every finite depth; hence Gz=0 mod p^(w+1) implies AXz=0 at that depth, and the w bound forces Xz≡0 mod p. Conversely any residue relation in ker(X mod p) lifts to an actual element of ker X: choose a lift z, then use surjectivity to cancel Xz with a correction divisible by p. This recovers the residue relation space from the Gram board alone.

Select the lexicographically first set of d coordinate vectors whose residues project to a basis modulo this relation space. Their principal Gram minor is the required integral basis minor, kept at the original sharp depth. This choice depends only on ker(X mod p). For every U∈GL_d(Z_p), replacing X by UX preserves the conditional frame law and this relation space, while multiplying the selected basis by U. The extracted basis is therefore Haar on GL_d(Z_p), not a biased selection from the isometry orbit. This invariance concerns the underlying basis distribution; the procedure observes only its Gram minor.

## One draw, or stop online

For a fixed oversampling parameter r≥0 the exact acceptance probability is
    Π_(j=r+1)^(r+d)(1−p^(−j)),
by counting independent rows over F_p. Its failure lies between p^(−r−1) and p^(−r)/(p−1). Thus logarithmic overhead in the inverse failure tolerance suffices for a single draw, and the scale is necessary within this sampling model.

For an online draw, keep exposing the new Gram row and column until the list authenticates. Below d columns never accept. At rank i mod p the next uniform column improves rank with probability 1−p^(i−d). The waiting times are geometric, and these rank-by-rank success probabilities are fixed, so the expected number of columns is
    d + Σ_(j=1)^d 1/(p^j−1).
The excess is bounded above by 2 even at p=2 (for j≥2, 1/(2^j−1)<2^(1−j)). The probability of needing more than d+r columns is exactly the fixed-draw failure just computed. Left-GL invariance remains valid at the stopping time because both the stopping rule and the chosen relation-space basis are invariant. In either mode the acceptance resolution is w+1 and only the final isometry readout pays the dyadic w+3 precision.

## One spare column gives an all-prime basis certificate

For a frame sampled from Haar on the profinite integers, acceptance at all primes has probability
    Π_p Π_(j=r+1)^(r+d)(1−p^(-j)) = Π_(j=r+1)^(r+d) ζ(j)^(-1).
For r≥1 this has a strictly positive lower bound uniform in d, since Σ_(j≥2)(ζ(j)−1) converges. At r=0 the factor indexed by 1 makes the probability zero. The accepted local extraction gives a single **profinite** basis, not automatically an integer subset of the columns: even the rank-one row (2,3) is onto over the profinite integers although neither of its two columns is a global basis.

If the frame X and fixed A are integer matrices and the **exact integer** Gram board G is retained, there is a global extraction that uses linear combinations rather than one fixed subset of columns. Denote by Δ_d the positive gcd of the d×d minors (zero if rank is below d). The same integer Smith presentation gives
    Δ_d(G) = |det A| Δ_d(X)^2.
Thus Δ_d(G)=|det A| authenticates that X maps Z^(d+r) onto Z^d, using only the exact Gram board and the known determinant. On acceptance the saturated integer kernel of G equals the kernel of X: over Q, X is onto, X^t injective, and A nonsingular. Complete a basis of this saturated kernel to an integer unimodular basis, and take the Gram block on the complement. Since X is onto, its restriction to that integer complement is a Z-basis of Z^d, so this block is integrally congruent to A. The operation supplies a joint integer frame from the full comparison, not merely separate local representatives. It does not bound the height of that frame by the local cutoff w.

For integer X sampled uniformly from increasing boxes the acceptance density is the same zeta product, by the [Wang–Stanley integer Smith distribution theorem](https://arxiv.org/abs/1506.00160) in its all-unit-invariant-factor case. This ingredient concerns the integer sampling density; the authentication identity and kernel completion are deterministic. A local finite sample at only finitely many primes certifies joint status there, but cannot by itself exclude an extra divisor outside those primes.

## Explicit height of the integer lift with one spare column

When r=1 and the exact Gram is accepted, let v be the primitive generator of its integer kernel (unique up to sign). The cofactor vector of X is primitive since Δ_d(X)=1. Cauchy–Binet on the complementary minors gives the exact marked identity
    adj(G)=det(A) v v^t.
If H=max(1,max|G_ij|), Hadamard therefore gives B=||v||_∞≤d^(d/4) H^(d/2)/√|det A|. One can complete the kernel to an integral basis with every complement coefficient O_d(B), as follows.

Choose an index with |v_i|=B. Use gcd(v)=1 to choose a Bézout row z with z·v=1: choose each other z_j modulo B, represented with |z_j|≤B, to obtain the required congruence, then solve for z_i. This gives ||z||_∞≤(d+2)B. The desired complement is ker_Z(z), because z·v=1. Delete a coordinate j with z_j≠0. In the remaining coordinates this kernel projects to the lattice defined by the single congruence Σ_(i≠j) z_i y_i≡0 mod z_j. It has index |z_j|, since the row z is primitive. A Hermite-normal-form basis has all entries bounded by |z_j|; reinsert the deleted coordinates using the defining equation, whose resulting entries are bounded by d||z||_∞. This proves the height bound for the exact shared integer comparison.

The dependence on real height cannot be replaced by the largest local Smith exponent. In rank one take A=(1) and X=(F_n,F_(n+1)) for consecutive Fibonacci numbers. The frame is onto at every prime and w=0. But any integer column combination that produces a basis has F_n a+F_(n+1)b=±1; Cassini gives a≡±F_n mod F_(n+1), so |a| is at least F_(n−1) up to the equivalent choice of sign. Thus a shortest such lift has coefficients of order √H while the local precision never increases. The adjugate extracts the missing real budget in the *same* marked comparison, rather than asking for an independent local invariant.
