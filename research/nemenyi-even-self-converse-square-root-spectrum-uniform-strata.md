# Uniform squarefree spectral strata and paired eigenvalues in self-converse tournaments

Standalone pure graph mathematics pass 000082 (manifest small-memory key agreement; source methods excluded). Continues the full reflective characteristic-polynomial dictionary.

At even n=2k, every self-converse tournament over F2 has characteristic polynomial that is a perfect square. Writing the half-size symmetric f(z)=g(z)^2+z h(z)^2, the unique square root of χ_A is
  s(λ)=g(λ²+λ)+λ h(λ²+λ).
The map from f to s is a bijection on monic binary degree-k polynomials (use the unique basis 1,λ over F2[λ²+λ]). Thus no generic factorization ambiguity hides in the square-root register itself.

## Exact labeled census per squarefree shadow spectrum
For each monic squarefree degree-k f compatible with the required trace coefficient binom(k,2) mod2, the number of fixed-R tournaments whose symmetric shadow has char polynomial f is EXACTLY
 C_k=|O_dot(k,2)|·2^(binom(k,2)+1),
the same as the nilpotent stratum. It is independent of the factorization pattern of f. Moreover every such tournament is cyclic as a binary linear operator, even though its full characteristic polynomial is a square.

Proof of the square formula is immediate from χ=f(z)+λ f'(z), f'=h² and z+λ=λ². For the census, a symmetric K with squarefree char polynomial f is a cyclic self-adjoint operator with module R_f=F2[z]/f a product of finite fields. Every compatible nondegenerate symmetric bilinear pairing on this regular module has the form Tr_(R_f/F2)(cxy) with c a unit: this is because the trace pairing is nondegenerate on the separable product, and self-adjoint multiplication forces the bilinear pairing to be a linear functional of xy. Multiplication by the square root of c on each finite-field factor makes any two such forms isometric. These forms are nonalternating, since their evaluation on x=x is a nonzero linear functional of x²; over F2 a nondegenerate nonalternating symmetric form is equivalent to the standard dot product (orthogonal splitting of norm-one vectors, or standard symmetric bilinear classification). Thus every f has at least one dot-self-adjoint realization, and all realizations form one free O_dot(k,2)-orbit. Freeness is because a commuting isometry is multiplication by a unit r with r²=1, forcing r=1 in a reduced ring. There are exactly |O_dot(k,2)| realizations.

Each K with compatible trace has the same number of fixed-R preimages: in A=[[B,C],[I,B^t]], B is any marked tournament with fixed off-diagonal score parity equal to diag K. Its parity hyperplane fibers have 2^(binom(k,2)−k+1) off-diagonal choices and 2^k independent diagonal choices. Then C=K+BB^t is forced. Thus each K has exactly 2^(binom(k,2)+1) preimages. This proves the exact stratum census.

For cyclicity, over the algebraic closure the kernel of A−λI is the kernel of M+λJ with M=(λ²+λ)I+K. If M is nonsingular, rank-one update has kernel dimension at most one. If M singular, the squarefree hypothesis makes its kernel a single eigenspace with nonzero dot norm: distinct eigenspaces are mutually perpendicular and the whole form nondegenerate. Thus the all-ones vector has nonzero pairing with that one-dimensional kernel (in char2 u^t x squared equals x^t x). For λ≠0, adding λuu^t increases rank by one, so the updated matrix is nonsingular. If λ=0, kernel dimension is exactly one. Hence every eigenvalue of A has geometric multiplicity one, which is the cyclicity criterion. We do not claim squarefree f necessary.

## Literal odd-cycle dictionary for the nilpotent point
The earlier nilpotent condition is f=z S_(2k−1)(z), where S_j are the Pascal/Dickson recurrence polynomials. Its nonzero roots are
 z=r/(1+r)^2,
with r running through nonidentity (2k−1)th roots of unity, identifying r with r^-1. All are distinct after that identification, since r solves z r²+r+z=0. There are k−1 roots, plus zero, so this nilpotent shadow is always squarefree. Its shadow Frobenius cycles are exactly doubling on reciprocal residue pairs modulo odd 2k−1, a genuine degree-two odd-cycle clock inside a size-2k nilpotent tournament. This supplies a second proof of the same uniform C_k preimage count at the nilpotent stratum, with explicit arithmetic factor degrees via odd divisors d of 2k−1 and the least e with 2^e≡±1 mod d.

## A uniform positive fraction of cyclic reflective tournaments
For k≥3, exactly 2^(k−2) squarefree monic binary degree-k polynomials have each prescribed trace bit. One quick proof: the total squarefree count is 2^(k−1) from the Euler product ∏_P(1+u^deg P)=(1−2u²)/(1−2u). Weight a polynomial by (-1)^(its trace coefficient), a multiplicative character; the generating series over ALL monic polynomials is 1 since trace bits cancel at every positive degree. Thus the signed squarefree series is 1−2u², so the two counts agree for k≥3. (At k=2 both squarefree polynomials have trace one.)

Consequently for k≥3 a uniform fixed-R even-order tournament has probability exactly
 2^(k−2) C_k /2^(k²) = c_k/2
of lying in a squarefree shadow stratum and is cyclic there. The product c_k=∏_{j≤floor((k−1)/2)}(1−4^−j) tends to a positive constant. Uniform unlabelled self-converse tournaments have the same asymptotic lower bound for cyclicity, by prior asymptotic rigidity. No claim is made about the additional nonsquarefree shadow strata.

Three archive roots: degree-two Moore odd cycles as reciprocal residue clocks, Fermat prime/Zsigmondy factor lengths, and the triangular staircase Young diagram's two-leg folding. The perfect-square spectral register is not a general classification of tournament isomorphism; it is a particularly sharp exact dictionary within the fixed-converse family.

Previous spectral theorem https://github.com/eliottcassidy2000/math/commit/b78f6a8b8df32e136e7aae870cff9da3e5f00474 and rigidity https://github.com/eliottcassidy2000/math/commit/5b0fb912606266799c84d1dfa93a4160c22a4352 .
