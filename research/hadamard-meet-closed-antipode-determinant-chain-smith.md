# Exact marked determinant and chain Smith law for meet-closed Ferrers states

Second mathematical rotation pass, source 000140: read [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/tex/intro.tex), [fractional-certificate idea](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/tex/weights.tex), and the [boundary determinant mechanism](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000140-aaronson-ambainis-proof/tex/boundary.tex) through the root-count argument. This is standalone incidence algebra and integral geometry, not the source's algorithmic or cryptographic applications, and no Lean build rerun.

Let F be a nonempty meet-closed family of subsets of [n], with the property that every lower cover J<I in its inclusion poset removes exactly one element. This includes all order ideals of any finite poset, as well as downward-closed families. Let N=|F|, E_i the number of physical cube edges inside F differing at coordinate i. Define the separate-coordinate antipode kernel
 K(I,J)=prod_{i: 1[i in I]=1[i in J]} t_i.
The source's scalar kernel is the specialization t_i=t.

**Theorem 1.** Exactly, as a polynomial,
  det K = prod_i t_i^(N-2E_i) (t_i^2-1)^E_i .
Thus all directional boundary-root bounds are saturated on this family, and no hidden roots remain. In particular det K(t)=t^(nN-2E)(t^2-1)^E, E=sum E_i.

Proof. Work initially in Laurent polynomial ring. K(I,J)=[prod_i t_i] [prod_{i in I}t_i^-1] [prod_{i in J}t_i^-1] f(I meet J), where f(S)=prod_{i in S}t_i^2. For a meet-closed family, the meet kernel factors as Z diag(g(I)) Z^T with Z the order zeta matrix and f(I)=sum_{J<=I}g(J). The zeta matrix is unit triangular in a linear extension. At fixed I, let R(I) be the elements i such that I\{i} is a lower cover. Every proper subobject of I is in some lower-cover principal downset. Inclusion-exclusion over these downsets (their meets are in F) gives
  g(I)=sum_{S subset R(I)} (-1)^|S| f(I\S)
      =prod_{i in I\R(I)}t_i^2 prod_{i in R(I)}(t_i^2-1).
Multiply the diagonal factors g and the row/column monomials: every occurrence of a removable element i contributes one factor t_i^-2 (t_i^2-1). Their number is E_i; all other factors cancel apart from prod_i t_i^N. Since 2E_i<=N (edges along a coordinate form a matching), exponents are nonnegative.

For uniform t in Q[t,t^-1], row/column scaling by monomials and zeta factors is unimodular, so exact Smith factors away from t=0 are (t^2-1)^|R(I)| sorted by exponent. No arbitrary change of local comparison marks is needed. This gives the full two nonzero-root elementary divisors.

## Theorem 2. Exact zero-root Smith factors for chain ideals.

For a chain of length n>=1, its N=n+1 ideal states have prefix lengths 0,...,n and kernel K_(i,j)=t^(n-|i-j|). Over Q[[t]] the elementary divisors are:
  1,1, then n-1 copies of t^n.
This is the full t-adic Smith list, not merely the determinant valuation; and the same exponent list holds over Z_p after substituting t=p.

Proof. Use the two endpoint states as pivot block [[t^n,1],[1,t^n]], invertible in Q[[t]] with determinant t^(2n)-1 a unit. For the interior states 1<=i<=j<=n-1, Schur complement entry is exactly
  t^(n+j-i) (1-t^(2i))(1-t^(2(n-j))) / (t^(2n)-1).
The symmetric entry for j<=i follows by symmetry. All entries divisible by t^n, and after dividing by t^n its matrix reduces to -I modulo t (off-diagonal entries have an extra positive exponent). Hence the claimed Smith factors; over Z_p the same units and congruence work. The sum of valuations n(n-1) matches the boundary root count, but the two uncharged endpoint directions are explicit.

For disjoint chains of lengths n_1,...,n_w, the ideals form a product of prefix states and the kernel is a tensor product of the chain kernels. Thus the t-adic exponents are the sums of chosen chain exponents, including multiplicities, and the exponent-generating polynomial is
  prod_i (2+(n_i-1) z^n_i).
For two chains of lengths 2 and 4 (3x5 ideals), the exponent counts are 4 at zero, 2 at 2, 6 at 4, and 3 at 6. Its boundary exponent is 46, inner edge count 22, determinant t^46 (t^2-1)^22 on 15 states in 6 physical coordinates. This retains the exact hidden-height distribution that the four-bit lossless address theorem does not measure. For chain lengths 2 and 2, the exponent list is 0x4, 2x4, 4x1.

## Verification
119 generated finite poset ideal matrices checked with integer-valued distinct t_i=2,3,5,7,11,13 using exact Bareiss determinants; all agree with the directional factorization. 9,396 minors of the prefix-chain matrices n<=6 at t=2 and 3 checked the minimum valuations of each minor size k, namely max(0,k-2)n. All passed. The proofs do not depend on finite checks.

Three archive bridges: [Ferrers grid lossless addressing](https://github.com/eliottcassidy2000/math/commit/7a8260af588362acc1a0480c708359a5ced3b38c), [Frobenius integral converse eigenlattice](https://github.com/eliottcassidy2000/math/commit/767578a48e7c920009e4d66f8686eaae27489ca1), [projective pencil metric](https://github.com/eliottcassidy2000/math/commit/20df9bdcb204cdf82ee4a63db7caa241a97b2f34). The new exact determinant and zero-root Smith register preserve the physical coordinates and the entire chain height budget. They are a finite comparison model, not a proof of an open arithmetic conjecture.
