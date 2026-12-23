# All-precision automorphism count of a two-shore Smith transfer, arbitrary multiplicity

Extend Shannon's all-order odd-prime last-slope law (2ab8347ebdab74cf30fc530fdf9ff70e80e76e4d) and Fermat's two-arrow local module classification (seminar 1798030688.979279). Work in the split-center conductor order; the arbitrary multiplicity Smith exponents control not only object types but EXACTLY the excess local transport at each precision.

Let p be prime, c=p^t u, u a p-adic unit. On two equal free shores of rank r, normalized arrows X=diag(p^a_i), Y=u diag(p^(t−a_i)), 0≤a_i≤t. Let m_a count entries of exponent a, and F_s(q)=prod_(j=1)^s(1−q^-j) with F_0=1.
For precision h≥1 define
 E_h=Σ_(i,j) min(h,a_i,a_j,t−a_i,t−a_j),
 M_h=Σ_(h≤a≤t−h) m_a.
An empty middle interval contributes zero.

**Theorem.** The full endomorphism ring of the reduced module has cardinality p^(h r²+E_h). Its automorphism group has cardinality
 p^(h r²+E_h) F_(M_h)(p)^2 prod_(a<h or a>t−h) F_(m_a)(p).
The IMAGE of the integral automorphism group at every precision has cardinality
 p^(h r²) prod_(a=0)^t F_(m_a)(p).
Thus their ratio is the exact hidden local transport index. It can grow polynomially in p^h until all conductor depths have appeared; after h>floor(t/2) it stabilizes at p^(Σ_(i,j)min(a_i,a_j,t−a_i,t−a_j)). This does not require the slope-induced order to be maximal.

## Entrywise proof

An endomorphism consists of two r-square matrices P,Q satisfying QX=XP and PY=YQ mod p^h. For a_i≥a_j, let d=a_i−a_j. The two entry equations reduce to
 p^a_j (Q_ij−p^d P_ij)=0,
 p^(t−a_i) (Q_ij−p^d P_ij)=0.
Hence one linear combination vanishes modulo p^(max(0,h−s_ij)), where s_ij=min(a_i,a_j,t−a_i,t−a_j). For a_i<a_j interchange the roles of P and Q. Each entry pair has precisely p^(h+min(h,s_ij)) solutions, independently. This proves the endomorphism count.

Modulo p, if s_ij≥h no condition remains. Precisely those pairs with BOTH exponents inside [h,t−h] have this property. For all other pairs, unequal exponents give one forced zero (Q if a_i>a_j, P if a_i<a_j); equal exponents force P_ij=Q_ij. Sort exponents in ascending order, treating the entire middle band as one block. Thus P and Q are opposite block triangular, with common diagonal blocks on every outer exponent and independent M_h-square matrices in the middle. An endomorphism is invertible iff both matrices are invertible mod p: their diagonal blocks are independent uniform matrices, except the specified shared ones. Multiplying the corresponding unit fractions proves the formula. This analysis handles t even, t odd, and h beyond the conductor without changing the marked basis.

Over Z_p the same relations have no torsion error; Q_ij=p^d P_ij, or the opposite. The integral endomorphism lattice is free of rank r² and its reduction modulo p^h maps injectively into the finite ring: if both matrices vanish mod p^h, divide the pair by p^h in the same commuting frame. Invertibility is determined by the shared diagonal block at each exact exponent a. Every such unit modulo p^h in the integral endomorphism lattice lifts to an actual integral automorphism by the mod-p unit test. This gives the stated cardinality and index. For h>t/2 the middle is empty, all unit fractions cancel, and E_h has stabilized.

## Exact examples and check

For t=3 and exponents a=(0,1,2,3), r=4, at h=1 the middle consists of the ranks at 1 and2 (total2). E_1=4, so the full group count is p^20 F_2(p)^2 F_1(p)^2, versus image p^16 F_1(p)^4. At h≥2 the index is p^4. The local excess is from four missing mixed middle entries, not from a determinant mismatch of the two separate arrows.

For t=4 and a=(2,...,2) all r identical midpoint columns, h≤2 has X=Y=0, hence the full group is GL_r(Z/p^h)^2; integral image is a diagonal common group. For h>2 the index stabilizes at p^(2r²), irrespective of h.

Independent complete finite enumeration: p=2 at h=1,2 and p=3 at h=1; all 0≤a≤b≤t≤4 at rank2 (105 parameter choices). Enumerate P,Q, check both modular arrow commutators and unit determinants. Both full-ring and unit-group cardinalities match every formula.

The two-slope modulus is not itself a cryptographic or complexity assumption: this is ordinary finite ring algebra. In a Clifford application the Morita matrix block has an actual named inverse; count the module automorphism group in the Morita coordinates, without multiplying by arbitrary changes of that fixed matrix block.

## Archive perspective

- [Named split/Jordan fourth-sheet capacity](hadamard-four-sheet-cross-ratio-centralizer-exact-capacity-20261223.md): that centralizer quotient retained exponent multiplicities; here each finite precision merges an exact middle Ferrers band, and the hidden automorphism index measures the difference.
- [All-precision named Smith flag](https://github.com/eliottcassidy2000/math/commit/720a7a0ca90222e659698607f46fa96cf5570cb2) and [delayed common-field fork](https://github.com/eliottcassidy2000/math/commit/477c94febfa907f4c51726af5f97c738e274ffba): the present torsion excess is a pairwise min of actual Smith depths, not a new independent residue field.
- [Marked integral positive height-one banks](hadamard-prime-power-cyclotomic-global-height-one-marked-bank-20261223.md): equal integral capacity alone does not imply local transport surjectivity. The formula gives a precise failure budget for the two-shore order.
- [Hurwitz exact global/local automorphism index](https://github.com/eliottcassidy2000/math/commit/6e64c1e00ab3fe9a8e6a6694ae4f8d83509890db) motivates separating full finite automorphisms from restrictions of the genuine common map.

Next: descend this count through the nonsplit unramified quadratic shore involution. It exchanges paired Smith exponents, and the finite unit fraction should be computed on the actual descended diagonal factors rather than naively squaring a count from the split case.
