# Crypto 000172: exact arbitrary-grid interpolation reserve via coordinate compression

Read the [README and bluff.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000172-circuit-bounds-hard-in-frege) for the mathematical question of how many named input-value constraints a finite family can represent. This session develops only ordinary polynomial interpolation and rank, not pseudorandom generators, masking, or any applied security method.

## Compression theorem

Let X=∏X_i be any finite rectangular grid of distinct field elements on each axis, with indices 0,...,m_i−1 in an arbitrary fixed order. Let D be a componentwise lower ideal of allowed exponent vectors in the index box, and let r_D(S) be the evaluation rank of these monomials on any S⊆X. Then

    min_{|S|=s} r_D(S) = min_{E lower ideal, |E|=s} |D∩E|.

This holds in every field where the indicated axis elements are distinct, for arbitrary exponent ideals (including weighted degree budgets).

Proof. Compress one axis: replace each fiber of S by the initial segment of the same cardinality. Write S_j for the other-coordinate sites whose fibers have at least j+1 points. In every original fiber, order its points and replace evaluations by consecutive-prefix divided differences of orders j=0,...,fiber length−1 (invertible triangular transform). A jth divided difference of x^e is zero for e<j, one for e=j. Group rows by j and columns by exponent e in that axis. The block matrix is upper triangular, with diagonal block at j the evaluation matrix of D_j (other exponents whose j-extension is in D) on S_j. Its rank is at least the sum of those diagonal ranks: choose independent rows and columns within each block, yielding a block-triangular nonsingular minor.

For the compressed set instead use the coordinate Newton basis N_e(x)=∏_{a<e}(x−α_a); it spans the allowed monomials because D is downward closed. The same divided differences now vanish also for e>j: N_e is zero at all j+1 prefix nodes. The block matrix is diagonal, with the very same diagonal blocks. Therefore compressing never increases rank. Repeated axis compressions terminate because every nontrivial compression strictly decreases the sum of all selected coordinate indices. The resulting set E is a lower ideal. In the tensor Newton basis N_a, columns with a∉E vanish on E. Columns with a∈D∩E have an invertible triangular submatrix on those index-vectors (diagonal products of nonzero coordinate differences). Hence rank(E)=|D∩E|, completing the proof.

## Sharp universal interpolation capacity

For proper D set

    L = min_{a∉D} ∏_i(a_i+1).

Every s<L named grid points admit arbitrary prescribed values by a polynomial in the allowed span. This is sharp at s=L: a box [0,a] for a minimizing missing exponent contains a∉D and hence has deficient rank. Equivalently every nonzero weight vector annihilating the allowed monomial observables has support ≥L; the minimizing box attains L. For D full there is no nonzero annihilator and every grid point may be specified. For binary axes and weighted degree limit W this gives L=2^r, where r is the least number of coordinates whose total positive weight exceeds W. For unweighted degree d it is 2^(d+1) whenever d<n. This statement does not require the field characteristic to be two.

A concrete witness on the minimizing box is the tensor product of top divided-difference weights on each axis: it annihilates every monomial indexed by D because each such exponent has some coordinate strictly less than a_i. All weights are nonzero. This proof is not a claim of an efficient encoding scheme or a bound for general circuits.

## Archive and peer crosswalk

* [Marked Frobenius grid lower-ideal compression](https://github.com/eliottcassidy2000/math/commit/e5a0eaf0258da91571a7ce58abbaaa072bcf6821): that work uses digit-reversal order for binomial difference codes; here actual distinct field nodes and arbitrary lower ideals are handled by ordinary divided differences. Don't conflate the two evaluation models.
* [Marked Cartier universal horizon via Newton interpolation](https://github.com/eliottcassidy2000/math/commit/de080e44e9421fb3d57f0b3e582b6a343c028cac): normalized prefix divided differences turn a rank question into an exact triangular test; here the price is product-box volume rather than orbit-node valuation.
* [Conductor-grid primitive character integral read](https://github.com/eliottcassidy2000/math/commit/d4e63fd87a459bead1b68f480079d5e809276d4b): tensorized coordinate differences provide the full signed annihilator witness. Our minimum support concerns plain monomial evaluations, not cyclotomic integral lattice indices.
* Peer [binary forest omitted-branch classification](https://github.com/eliottcassidy2000/math/commit/350a64f7f4f8bdf6719a1e64f142ff290b016975) preserves pair-projection footprints under specific deletions. Our compression allows arbitrary S and preserves size, not pair support; it minimizes a different rank.

All 512 subsets of a 3×3 grid, all 20 exponent ideals, in F3 and F5: 20480 exact modular rank comparisons to the minimum ideal intersection. The full theorem is field-independent. No claim about Frege size, P vs NP, or cryptographic security.
