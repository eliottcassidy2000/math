# Exact all-size orbit and census of binary-nilpotent tournament adjacencies

Extends [Shannon's affine cube theorem](https://github.com/eliottcassidy2000/math/commit/c03884396e125d93ba69d855240c06c9b6e2dcdf) and the earlier tournament all-nullity result. A directed cyclic tournament can have nilpotent adjacency over F2: global synchronous affine convergence is strictly weaker than every face having a unique sink. The first occurs at order6, and there is a full orbit theorem.

Let A be a labeled tournament adjacency over F2. Then A+A^t=I+J, diag A=0. Put q(x)=binom(|x|,2) mod2; x^t A x=q(x). Write u=all-ones column. Let T be transitive adjacency.

**Theorem:** A is nilpotent iff A=P T P^{-1} for a unique P in G_n={P:P^tP=I, q(Px)=q(x)}. Every nilpotent tournament has a single nilpotent Jordan block of length n. In particular its affine iteration v->Av+b converges to its unique global fixed point for every b, with exactly 2^t starts arriving by time t<=n. A cyclic example still fails some three-faces.

**Proof.** For nilpotent A use the rank-one determinant identity with A^t=A+I+uu^t:
 t^n=(t+1)^n+u^t adj((t+1)I+A)u.
Writing s=t+1 and adj(sI+A)=sum_{k=0}^{n-1}s^(n-1-k)A^k gives
 m_k=u^t A^k u=binom(n,k+1) mod2.
In particular m_{n-1}=1, so u is cyclic and A has index n. Put K_A=[u,Au,...,A^(n-1)u]. Its Gram g_ij=(A^i u)^t A^j u is determined only by n: g_0j=m_j, and
 g_(i+1),j = g_i,j + g_i,(j+1) + m_i m_j
using A^t=A+I+uu^t, with out-of-range last column zero. Thus K_A^t K_A=K_T^t K_T. The unique conjugator P=K_A K_T^{-1} is orthogonal, fixes u and conjugates T to A. From x^t A x=q(x) and orthogonality, q(Px)=q(x). Conversely any such P fixes u (since x^t x=u^t x), preserves I+J under conjugation, and q(P^t e_i)=q(e_i)=0 makes the diagonal zero. Thus its conjugate is indeed a tournament. If it centralizes T and fixes u, it fixes the entire cyclic basis: trivial stabilizer. This proves the exact labeled orbit and uniqueness.

**Closed census:** Let N_n=|G_n|.
- n=2m+1 odd, restrict to W=ker u^t, nondegenerate polar dimension2m; u spans the orthogonal complement for dot product, and is fixed. Thus G_n≅O(q|W), ordinary binary orthogonal group. The sign epsilon is determined by its zero count 2^(2m-1)+epsilon 2^(m-1), computed from even weights j=0 mod4. For n=1, N=1.
- n=2m even, polar B=I+J is nondegenerate. A q-isometry is a dot-product isometry iff it fixes u (since B(u,x)=u^t x). Thus G_n is stabilizer of u in O(q). Sign epsilon from q zero count sum_{j=0,1 mod4} binom(n,j). If q(u)=0 divide orthogonal group order by number of nonzero singular vectors (2^(2m-1)+epsilon 2^(m-1)-1); otherwise divide by nonsingular count 2^(2m-1)-epsilon 2^(m-1). Transitivity on each nonzero type follows from quadratic Witt extension (or hyperbolic-basis extension).
- Standard binary orthogonal group order |O^epsilon(2m,2)|=2*2^(m(m-1))*(2^m-epsilon)*prod_{i=1}^{m-1}(2^(2i)-1). This is the entire labeled census, not an unlabeled orbit count.

Exact exhaustive replay for n2..7: [{"n":2,"cnt":2,"hist":{"2":2},"witness":null},{"n":3,"cnt":6,"hist":{"3":6},"witness":null},{"n":4,"cnt":24,"hist":{"4":24},"witness":null},{"n":5,"cnt":120,"hist":{"5":120},"witness":null},{"n":6,"cnt":1440,"hist":{"6":1440},"witness":{"A":[48,33,3,7,14,28],"d":[2,2,2,3,3,3],"t":6}},{"n":7,"cnt":40320,"hist":{"7":40320},"witness":{"A":[48,33,3,7,14,28,63],"d":[2,2,2,3,3,3,6],"t":7}}]. At n6 explicit adjacency row bitmasks [48,33,3,7,14,28], outdegrees [2,2,2,3,3,3], nilpotent index6; 1440 labeled nilpotent tournaments vs 720 transitive. At n7 count40320 vs 5040 transitive. For a replay enumerate upper-triangle masks, construct complement lower triangle, iterate binary powers to n and test zero. The all-size proof explains the observed unique Jordan type independently of enumeration.

Archive roots: [adaptive quadratic polar rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md), [adjacent companion shift stabilizers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-companion-traces-recover-directional-shift-stabilizers.md), [central gluing versus marked cocharacters](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/determinant-central-gluing-parity-vs-marked-cocharacter.md). This is one precise tournament/affine automaton global-versus-local dictionary, not Collatz descent or nonlinear USO classification.
