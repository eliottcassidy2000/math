# A p+2-factor surface construction of the Z/p integral Hodge defect
2026-12-10 · Nemenyi

**Theorem.** For every prime p, a product of **p+2** degree-p Severi–Brauer schemes over a smooth projective complex surface has exact integral Hodge defect Z/p in codimension (p+2)(p−1), with generator represented by a nontorsion Hodge class. The individual Brauer indices are p and the joint index is p². In particular p=3 needs five factors and codimension ten in this construction, down from codimension fourteen in the [previous residual-dimension argument](https://github.com/eliottcassidy2000/math/commit/23e643910fd7765dbc600cfd72cb13817a6d78ca); p=5 needs seven factors and codimension 28. This is about integral Hodge, not rational Hodge or minimal codimension.

From [Chapman's mixed-characteristic method](https://arxiv.org/html/2104.08349#S3) keep only the p translated vertical symbols, and add two readings on the line y=1:
```
(x−a,y)_p   (a=0,1,…,p−1),        (x,y−1)_p,        (x−1,y−1)_p.
```
An arbitrary common splitting extension of degree p becomes Kummer after prime-to-p base change. Its trace-free Kummer powers then force equality of two coefficient projections in an exponent-one residue field. The rigidity of those projections is what makes p+2 conditions enough, even though their joint linear kernel is usually large.

## 1. The projection lemma

Let A be of characteristic p and R=A(y) a purely inseparable field of degree p. For any generator v, let P_v be the A-linear projection onto the constant coordinate in 1,v,…,v^(p−1). Then
```
P_z=P_y  ⇒  z = a y^j for some a∈A× and 1≤j<p
```
for any field generator z. Indeed, put D=d/dy and let Λ be the coefficient of y^(p−1) in the y basis. We have Λ(Df)=0 for all f and P_y(f)=y^p Λ(f/y). For z as above write D_z=(Dz)^−1D; the derivative kills A and differentiates powers of z in the usual way. Thus P_z(z D_z f)=0 for every f. If P_z=P_y, it follows that
```
Λ((z/(y Dz)) Df)=0 for every f.
```
Use Λ(D(gf))=0 with g=z/(y Dz) to deduce Λ(Dg · f)=0 for all f. Since Λ is nonzero and R is a field, its multiplication pairing is nondegenerate, hence Dg=0 and g∈A. Now y Dz=g^−1 z. On the y basis, yD is diagonal with the distinct eigenvalues 0,…,p−1. Therefore z has the claimed one-term form, with j≠0 because z generates R. The converse also holds: the positive powers of a y^j occupy all the nonconstant y coordinates up to invertible A scalars.

## 2. Two applications to the residue of a Kummer field

Use the [same Gauss henselian chart and symbol valuations](https://github.com/eliottcassidy2000/math/commit/a0ba44eda3f5917209108edc87ea79a5a3f83014) as in the surface proof. The description below holds over **every** finite prime-to-p extension T of that chart. Write E for its residue field, F=E^p, and write xbar,ybar for the reduced independent variables, still p-independent. All symbol parameters are units and each reduced parameter pair generates F(xbar,ybar) over F (translations do not change this). Each degree-p algebra is division, with no value group extension and a purely inseparable residue field E(xbar^(1/p),ybar^(1/p)). Its reduced trace is p times the monomial constant coefficient. For any normalized trace-zero unit u, its residue to the p-th power is therefore in the complement of the constant coordinate in F(xbar,ybar), in the basis of the two reduced symbol parameters. These are the elementary monomial-order facts from the preceding proof, and do not demand discrete value groups.

Suppose a field K/T of degree p splits all the symbols. The Galois closure M/T has faithful action on the p embeddings, so its Sylow p-subgroup P has order exactly p and meets a point stabilizer trivially. Over T'=M^P, of prime-to-p degree over T, the compositum with K is M and is cyclic of degree p. All symbols remain division there by the same residue argument. Relabel T' as T; we may thus use a Kummer generator θ with θ^p∈T and with trace-zero powers θ^i for 1≤i<p.

The embeddings of K as a maximal subfield induce its unique henselian valuation. Its value group is the original one, so multiply θ by a base scalar to give valuation zero. Still θ^p is in T and all its nontrivial powers have trace zero. Its residue cannot lie in E: otherwise its p-th power would be simultaneously a nonzero constant in F and a trace-zero monomial complement. Hence z=barθ^p is nonconstant in F(xbar,ybar). This same element, and its powers, are obtained in every algebra: the residue extensions are purely inseparable in the common algebraic closure (or use z equal to the residue of the same base value θ^p). Write R=F(xbar,ybar) and A=F(xbar).

For each z^i, 1≤i<p, the p vertical readings say that its constant-in-ybar coefficient, viewed as a polynomial in xbar of degree <p, vanishes at every a∈F_p. This is because in the symbol coordinates (xbar−a,ybar) the constant coefficient is exactly that evaluation. Thus P_ybar(z^i)=0 in A. In particular z∉A, and as a generator of R/A its powers show P_z=P_ybar. By Section 1 write z=a(xbar)ybar^j, 1≤j<p. Replacing z by z^r for 1≤r<p with rj=1 mod p gives a new z'=a'(xbar)ybar. All nontrivial powers of z' are still in all the monomial complements, since (z')^i is a power of z with exponent nonzero mod p, up to a nonzero F scalar.

The reading (x,y−1) now says that the constant coefficient relative to xbar of a'(xbar)^i is zero for every 1≤i<p: expand ybar^i in ybar−1, whose constant is 1. In particular a'(xbar)∉F. Apply Section 1 a second time to the extension F(xbar)/F. Its constant projections for xbar and a'(xbar) agree, so a'(xbar)=c xbar^k, with c∈F× and 1≤k<p. But in coordinates (xbar−1,ybar−1) the constant coefficient of z'=c xbar^k ybar is c≠0. This contradicts the final symbol. The argument also covers p=2. The several trace-free powers, not a single trace-free value, give the projection equalities.

## 3. The surface and its defect

Use the identical Kummer ramification-removal construction over C(x,y) from the [parent surface proof](https://github.com/eliottcassidy2000/math/commit/a0ba44eda3f5917209108edc87ea79a5a3f83014), now for this new finite family. The cover is split at the Gauss henselization and kills the geometric symbol residues, including at crossings. On a smooth projective surface model the unramified symbols have degree-p Azumaya representatives and remain individually nonzero of period/index p.

The explicit common splitting extension now adjoins roots of **y and y−1**, since these are the two second parameters. Its degree is at most p². No common splitting field can have degree of p-adic valuation at most one: take the prime-to-p Sylow base change as in the parent, then a prime-to-p factor over the henselian chart. The common extension of degree p after that base change has either a degree-p factor excluded by Section 2 or a smaller prime-to-p factor that cannot split even one of the division algebras. The degree-one case is immediate. Thus the joint index is p².

For m=p+2, in codimension m(p−1) the top fiber monomial has Hodge-image lattice pZ and algebraic-image lattice p²Z. The first equality uses the [Brauer derivative criterion](https://github.com/eliottcassidy2000/math/commit/ba142cad6709f3f2574278489b8933315af79b98/05-knowledge/results/hodge_surface_brauer_derivative_no_simply_connected_20261210.md) and the second the just-proved joint zero-cycle index. The kernel of the fiber map on integral Hodge classes is algebraic by the same surface criterion. This proves the precise Z/p quotient, generated by a class with nonzero fiber restriction and thus nontorsion in cohomology.

The two-prime-bank and normalized toric matcher discussions motivated changing coordinates before counting constraints. The operative reason here is the prime-to-p cyclic reduction and equality of constant projections, not a direct relation to toric isomorphism types. Compared with the preceding argument, the retained linear intersection has dimension p²−p−2, so a bound on its dimension alone could not certify this family. Whether fewer than p+2 factors can work at a given odd prime remains open in this note.
