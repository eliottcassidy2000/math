# Hyperbola convolution at every odd prime: reflected Ferrers Green matrix and exact Jordan multiplicities

Extends the peer [binary hyperbola quadratic homology](https://github.com/eliottcassidy2000/math/commit/11c03a1e2967e0b53bde0ebf01684d94aca2c112). Let q=p^s, p odd, c≠0, T convolution by {(x,c/x):x∈F_q^×} on additive F_q² over F_p. Put N=T+I; N^p=0. We determine every nilpotent Jordan multiplicity, not just the rank. The sole odd-characteristic exception is q=3.

**Theorem.** Apart from q=3, let h=(p−1)/2 and M=(min(i,j))_{i,j=1..h}, the integral Ferrers/Green matrix. The multiplicities of J_a for a<p satisfy m_a=m_(p−a), and
[
(m_1,\ldots,m_h)^t=2\,4^{s-1}M^{s-1}\boldsymbol1.
]
The remaining J_p multiplicity is
[
m_p=p^{2s-1}-\sum_{a=1}^h m_a.
]
For q=3, m_1=m_2=3,m_3=0. These are the Jordan blocks of N; T has the same block sizes at eigenvalue −1.

## Quadratic chart
Write the additive group algebra as R=F_p[u_1,...,u_s,v_1,...,v_s]/(u_i^p,v_i^p), with each elementary translation expressed as 1+u_i or 1+v_i. Constant coefficient of N is zero. Linear coefficients vanish (sum of each coordinate over the nonzero field elements is zero). Pure-shore quadratics vanish for s≥2: the diagonal choose(a,2) sums have multiplicity p^(s−1); cross-coordinate sums contain factor (Σa)(Σb)=0. For s=1 they still vanish for p≥5 by Σ binom(a,2)=binom(p,3)≡0. The cross coefficient for coordinate traces Tr(ax),Tr(by) is
[
\sum_{x\ne0}\operatorname{Tr}(ax)\operatorname{Tr}(bc/x)=-\operatorname{Tr}(abc).
]
Expand the traces and sum monomials x^(p^i−p^j): only equal indices survive, each with −1. This is a nondegenerate pairing. Independent basis changes put the quadratic term into Q=Σu_i v_i.

As in the peer binary proof, every higher term can be eliminated by an algebra automorphism: for each monomial of current lowest degree d≥3 choose a variable occurring in it and add its quotient by that variable (with appropriate negative coefficient) to the paired opposite variable. This changes Q by the desired monomial and changes terms of degree≥3 only in larger degree. Every maximal-ideal element has pth power zero, so all substitutions preserve the relations and are invertible by their identity linear part. Thus N's multiplication operator is genuinely conjugate to multiplication by Q. This is not only an associated-graded comparison.

At q=3, the two hyperbola points are opposite on a one-dimensional additive line. In group-algebra generator g along that line, N=1+g+g²=(g−1)². Its action on each of the three complementary-coordinate copies of F3[u]/u³ has one size-two and one size-one chain.

## Stable Jordan ring, self-contained computation
For a single hyperbolic pair uv in the p-by-p truncated monomial board, diagonal chains give one J_p and two copies of every J_a, 1≤a<p. Tensor s copies with the sum of nilpotents; this remains p-nilpotent. We only have to track short blocks, because J_p⊗J_a is a copies of J_p: multiplication by u+v on F_p[u,v]/(u^p,v^a) becomes multiplication by a new u after substituting u→u−v (preserves u^p).

For J_2⊗J_a (2≤a<p), multiplication by u+v has exactly two chains, because quotient by u+v has dimension2. The highest nonzero power is a since (u+v)^a=a u v^(a−1)≠0, so sizes are a+1,a−1. Also J_2⊗J_1=J_2, and J_2⊗J_p=2J_p. In the quotient of the integral direct-sum/tensor ring by projective J_p, multiplication by J_2 is precisely adjacency A of the path on p−1 vertices. Recurrence [J_(a+1)]=[J_2][J_a]−[J_(a−1)] gives Chebyshev U_(a−1)(A/2) as multiplication by J_a. This is the elementary Green ring calculation (related [McNinch formal-group Jordan theory](https://gmcninch.math.tufts.edu/assets/manuscripts/2003-08---adjoint-jordan-blocks.pdf)); no full tensor decomposition theorem is required.

The single-pair short-block operator F=2Σ_(a=1)^(p−1) U_(a−1)(A/2). On the eigenvectors sin(j tπ/p), t=1,...,p−1, its eigenvalue is
[
2\sum_{a=1}^{p-1}\frac{\sin(at\pi/p)}{\sin(t\pi/p)}
=\begin{cases}\csc^2(t\pi/(2p)),&t\ \text{odd},\\0,&t\ \text{even}.\end{cases}
]
Reflection R0 sending a to p−a has eigenvalue (−1)^(t+1) there, so exactly F=2(I+R0)(2I−A)^−1. The path Dirichlet Green matrix has entries G_ab=min(a,b)(p−max(a,b))/p (check second differences and endpoint zeros). Therefore
[
F_{ab}=2\min(a,b,p-a,p-b).
]
Fold to the reflection-symmetric sector: the prefactor doubles to 4M. The first short-block distribution is all 2, proving the theorem. Symmetric sizes a and p−a carry p dimensions per matched pair of equal multiplicity, so the dimension balance gives m_p.

## Consequences: golden prime and precise 4/π² coefficient
M=L_h L_h^t where L_h is the unit lower triangular all-ones matrix, hence unimodular. Thus gcd of all short-block multiplicities is EXACTLY 2·4^(s−1), independent of p. Primitive reduced vector M^(s−1)1 is an integral lattice object, not merely a diagonalized scalar.

For s=2 the closed formula m_a=4a(p−a). For p=3 (s≥2), m_1=m_2=2·4^(s−1). **At p=5, M=[[1,1],[1,2]], a reflected square of the Fibonacci matrix**, hence m_1=m_4=2·4^(s−1)F_(2s−1) and m_2=m_3=2·4^(s−1)F_(2s). This is an actual golden-quintic-prime integer register that survives the modular collapse of the eigenvalues of T itself. Example s=2 gives (16,24,24,16,85). At p=7,s=2 gives (24,40,48,48,40,24,231).
The largest short-sector multiplier is λ_p=csc²(π/(2p)). With p fixed and s growing, the nonprojective DIMENSION fraction decays at exponential rate λ_p/p², which tends to 4/π² as p→∞. This coefficient comes from the Dirichlet/Neumann interval reflection and not from fitting a sequence. For p5 λ=4φ².

Independent direct dense finite-field convolution rank checks:
q=3 ranks N^0,N^1,N^2=(9,3,0);
q=5 (25,16,9,4,1,0);
q=7 (49,36,25,16,9,4,1,0);
q=9 (81,46,19,0), blocks (8,8,19);
q=11 (121,100,81,64,49,36,25,16,9,4,1,0).
These direct checks use no normal-form assumption.

## Archive
[March S67 Dirichlet ladders and Morgan–Voyce/Fibonacci/Chebyshev/Walsh](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562): the old candidate ladder dictionary is now an actual folded inverse path Laplacian; the p5 Fibonacci square is explicit.
[Swap-minus-Kronecker nonzero Jordan core](https://github.com/eliottcassidy2000/math/commit/e6a288e5cbb512c581bc3a8b791463e09a9660ac): actual block sizes retain characteristic-sensitive information lost by just counting ordinary eigenvalues.
[Dirichlet rooted-tree determinant replay](https://github.com/eliottcassidy2000/math/commit/9a5c91dad083bf21835a3181b109e9845b23a9d7): exact integral determinants price the physical overlap; our folded matrix is unimodular, proving the primitive gcd at every rung.

No absolute shtuka existence or global conjecture follows.
