# Hyperbola translation bank has exact binary homology, with a q=4 exception

Complements the [shift-intersection spectrum](https://github.com/eliottcassidy2000/math/commit/e7baf2b6f065ab9960f60f1b44b60b6bedac1756) by changing realizations: the real/integer spectrum and the modular characteristic-p operator carry different information.

Let q=2^s, c≠0, C={(x,c/x): x∈F_q^×}, and T convolution by C on functions on the additive group F_q². Over F2, T²=I since the group has exponent 2 and |C| is odd. Write N=T+I. **For s≥3, rank N=(q²−q)/2.** Thus T has precisely (q²−q)/2 Jordan blocks of size two at eigenvalue 1, and exactly q singleton blocks. At q=2 rank N=2; at q=4 rank N=4, an exceptional jump from the generic formula 6.

## Proof: the quadratic initial form determines the whole operator
Identify the binary group algebra with
R=F2[u_1,…,u_s,v_1,…,v_s]/(u_i²,v_i²),
setting u_i=g_i+1 and v_i=h_i+1 for additive coordinate basis translations. A group element with binary coordinate string ε is represented by ∏(1+u_i)^{ε_i}∏(1+v_i)^{ε'_i}. The coefficient of a squarefree monomial in N is the parity of hyperbola points carrying the named coordinates.

Constant coefficient vanishes and the linear coefficients vanish for s≥2. Every pure-shore quadratic coefficient vanishes for s≥3: the projection of C onto either shore consists of all nonzero vectors, and two independent coordinate functionals take value 1 on exactly 2^{s−2} vectors. A cross-shore coefficient using F2 linear functionals Tr(ax),Tr(by) is

Σ_{x≠0} Tr(ax)Tr(bc/x)=Tr(abc)

as an equality in F2. Expand both traces: Σ x^{2^i−2^j} vanishes when i≠j and equals 1 for i=j. The pairing Tr(abc) is nondegenerate. Independent basis changes therefore put the quadratic part of N in the form Q=Σ_i u_i v_i.

Now every higher-order term can be eliminated by an algebra automorphism. At the smallest remaining degree d≥3, for each unwanted monomial choose a variable u_i contained in it (or v_i with roles reversed). Replace v_i by v_i plus the product of its other d−1 variables. This changes Q by precisely the offending monomial; changes to all degree≥3 terms have strictly larger degree. The change has identity linear part and preserves the square-zero variable relations, since every element of the maximal ideal squares to zero. It is invertible by the finite filtration. Iterate in increasing degree. Consequently multiplication by N is conjugate as an F2-linear map to multiplication by Q, not merely equal in the associated graded.

For a single pair F2[u,v]/(u²,v²), the differential multiplying by uv maps 1→uv and kills u,v,uv. Its homology dimension is two. The full algebra is the tensor product of s such complexes with total differential Σ u_i v_i; over F2 the signs disappear. Künneth (or isolate the two-dimensional contractible complex span{1,uv} and two zero-differential singleton spaces, then distribute the tensor product) gives homology dimension 2^s=q. Since N²=0 on q² dimensions, q²−2rank N=q; this proves the formula.

## Tiny exceptions
At q=2, a singleton nonzero C gives a translation, so N=1+g for g of order2, rank2. At q=4 the three hyperbola points sum to zero, and any two are distinct nonzero additive-group elements. Thus C={g,h,g+h} in additive notation with independent g,h; the operator N factors as (1+g)(1+h) in group-algebra notation. Multiplication has rank 16/4=4. This is the literal four-site binary microcosm, not a failure of the general normal form at large q.

## All-prime companions
Over F_p for q=p^s, T^p=(q−1)I=−I by the freshman's dream, hence T is always invertible, with inverse −T^{p−1}. In characteristic p its only eigenvalue is −1 because X^p+1=(X+1)^p. Over C the translation eigenvalues are the usual Kloosterman values, with axes −1 and trivial value q−1. None vanish: a sum of q−1 p-th roots of unity cannot be zero, because its integer coefficient polynomial of degree≤p−1 would be a multiple of 1+X+…+X^{p−1}, requiring p|(q−1). Thus the integer convolution matrix has full rational rank and determinant prime to p. The singular object in characteristic two is specifically T+I.

Exact binary Gaussian elimination on T+I in q=2,4,8,16,32,64 yielded ranks 2,4,28,120,496,2016. The normal form proves all sizes and every c≠0.

## Three archive bridges
* [Session 116 arithmetic group-algebra audit](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/05-knowledge/results/session116_dimension_owner_towers_20261030/audit_arithmetic/AUDIT.md): the old all-units square-zero law gives T²=I, but not its rank.
* [Partial p-box graded Jordan tensor law](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/research/littlewood-crypto139-partial-p-box-graded-jordan-tensor-law.md): tensoring local nilpotent chains gives the exact homology register here.
* [Prime-power hyperbola phase limit](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/research/nemenyi-prime-power-hyperbola-phase-limit-law.md): the real phase families differ from the present integral/characteristic-two realization. The trace pairing is retained even when all complex eigenvalues collapse to one modular eigenvalue.

Rule 90 corresponds to linear square-zero directions in the elementary group algebra; here a quadratic hyperbolic pairing generates a genuinely new tensor homology rank. This is a finite-field structural theorem, not an absolute shtuka construction or prime theorem.
