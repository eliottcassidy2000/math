# Explicit elliptic sections from the eleven torus roots

**PROVED.** Over \(k_m(t)=\mathbf F_{2^m}(t)\), consider
\[
 \mathcal E:\quad Y^2+Y=X^3+t^{11}.
\]
Its Mordell–Weil group is torsion-free of rank \(2\gcd(10,m)\). The ranks over the fields of constants of sizes 2, 4, 32 and 1024 are respectively **2, 4, 10 and 20**. Over 32 each inverse pair of torus roots supplies two independent orbit sums. Over 1024 the separated roots supply twice that many independent sections. In these statements independence and spanning of the displayed orbit generators are over the rationals; their integral index over 1024 is exactly \(11^9\).

## One rational-function point

Use the three polynomials over \(\mathbf F_2\)
\[
 p=1+t^3+t^4+t^9+t^{10},\quad q=t+t^2+t^3,\qquad
 r=1+t^3+t^4+t^7+t^8+t^{14}+t^{15}.
\]
The section \(P=(p/q^2,r/q^3)\) satisfies the equation because \(r^2+q^3r=p^3+t^{11}q^6\). To find it, fix a denominator \(q\) and a numerator \(p\). Solving for \(r\) in this polynomial identity is binary linear algebra. [Certificate and bounded search](sections.py)

Pass to the hyperelliptic double cover \(C:w^2+w=t^{11}\). Adding \(w\) to the second coordinate makes the elliptic curve constant with model \(E_0:V^2+V=X^3\). The deck involution sends \(w\) to \(w+1\) and acts by negation on the elliptic point. Its constant Frobenius descends to the endomorphism
\[
 A(X,Y)=(X^2,Y^2+t^{11}),\qquad A^2=[-2].
\]
Indeed \(E_0\) has three points over \(\mathbf F_2\), hence trace zero. The same descent identifies sections with morphisms \(f:C\to E_0\) satisfying \(f(w+1)=-f(w)\). Such a morphism sends the unique point at infinity to the identity because \(E_0\) has no geometric nonidentity point of order two. Pointed morphisms correspond to \(\operatorname{Hom}(J(C),E_0)\). Every such homomorphism gives a section: the hyperelliptic involution acts by minus one on the Jacobian since each conjugate pair is linearly equivalent to twice infinity. This description is torsion-free and applies over each field of constants. In particular \(P\) has infinite order. [Ulmer, elliptic curves over function fields](https://math.arizona.edu/~ulmer/research/papers/2011.pdf)

Choose a primitive eleventh root \(z\) and let \(P_j=P(z^jt)\) for \(j\bmod11\). The original exponent matrix realizes these very roots as its geometric kernel. Its rotation \(t\mapsto zt\) has no fixed Mordell–Weil vector: a fixed point descends to the twist with parameter \(s=t^{11}\) and equation \(Y^2+Y=X^3+s\). Its trivializing double cover \(w^2+w=s\) is a rational curve. Every morphism from that curve to an elliptic curve is constant, and the required constant is fixed by negation. The same argument applies after clearing a denominator in a rational linear combination of points.

Therefore the only rational relation among the eleven translates of \(P\) is their sum being zero: the nontrivial rational irreducible representation of a cyclic group of prime order 11 has dimension ten. Their span is one line over \(L=\mathbf Q(\zeta_{11})\). The endomorphism \(A\) commutes with the rotation. If \(AP\) belonged to this line, a scalar of \(L\) would square to \(-2\) because \(A^2P=-2P\). The unique quadratic subfield of \(L\) is \(\mathbf Q(\sqrt{-11})\), so the two lines are independent.

The surface is a K3 elliptic surface. The displayed affine Weierstrass equation is smooth over every finite parameter (discriminant 1). At infinity set \(s=1/t, X'=s^4X,Y'=s^6Y\). The equation becomes \(Y'^2+s^6Y'=X'^3+s\). Its special fiber is one irreducible cuspidal cubic and the total surface is smooth there by the parameter derivative. This minimal Weierstrass model has fundamental line bundle \(\mathcal O(2)\) on the projective line. The canonical bundle formula gives trivial canonical bundle, and \(R^1 f_*\mathcal O=\mathcal O(-2)\) gives irregularity zero. Thus the geometric Picard number is at most 22 and the trivial fiber-and-section lattice already has rank two. The twenty orbit vectors attain the remaining upper bound. This also proves geometric supersingularity of the surface. [Schütt–Shioda, elliptic surfaces, canonical bundle and Shioda–Tate formula](https://arxiv.org/abs/0907.0298)

Over \(k_m\) the Frobenius permutes the basis indexed by \(j=1,\ldots,10\) of each line by \(j\mapsto 2^m j\). Its number of orbits is \(\gcd(10,m)\) because 2 generates \((\mathbf Z/11)^\times\). Their sums are a rational basis of the invariants. Over \(k_5\) these are explicitly \(P_j+P_{-j}\) and \(A(P_j+P_{-j})\), \(1\le j\le5\). The full geometric group is defined over \(k_{10}\), since its torsion-free lattice injects into the rational space already fixed there.

## The height pairing, the absolute index, and an integral basis over two

Use the Shioda height pairing. With no reducible fiber the height of each nonzero section is the even integer \(4+2(P\cdot O)\). Here \(q\) is squarefree, \(\gcd(p,q)=1\), and \(s^4X\) is finite at infinity. Each root of \(q\) gives intersection multiplicity one with the identity section (the pole order of \(X\) is two), giving **height 10**. The pairing is invariant under the rotations and constant-field Frobenius, which together act transitively on ordered pairs of different indices. Pairing \(P_i\) with \(\sum_j P_j=0\) therefore gives \(\langle P_i,P_j\rangle=-1\) for distinct indices.

The same affine permutations interchange any prescribed indices. Consequently \(\langle P_i,AP_j\rangle=\langle P_j,AP_i\rangle\). Functoriality of the height under a degree-two isogeny gives \(\langle Au,Av\rangle=2\langle u,v\rangle\); replacing \(v\) by \(Av\) and using \(A^2=-2\) makes the mixed pairing antisymmetric. Hence all the mixed entries vanish. In the two ten-element bases the Gram matrix is
\[
 (11I-J)\ \oplus\ 2(11I-J),
\]
where \(J\) is the all-ones matrix. Its determinant is \(2^{10}11^{18}\).

The order-eleven rotation acts on the global regular two-form \(dt\wedge dX\) by a primitive eleventh root. By the non-symplectic index theorem, 11 divides \(2^\sigma+1\), where the Artin invariant satisfies \(1\le\sigma\le10\). Thus \(\sigma=5\). The absolute Néron–Severi discriminant is \(2^{2\sigma}=2^{10}\). The trivial lattice is unimodular, all fibers are irreducible, and there is no torsion, so this is also the full height discriminant. Comparison with the displayed Gram matrix proves the index \(11^9\). In particular the generators give a full basis after reduction modulo two. [Nygaard, Theorem 2.1](https://www.numdam.org/item/CM_1980__42_2_245_0/) · [Matsumoto, Lemma 8.3, including characteristic two](https://doi.org/10.1017/nmj.2022.20) · [Shioda height and discriminant](https://arxiv.org/abs/0907.0298)

There is no index at the bottom field. The rank-two group over \(\mathbf F_2(t)\) is a torsion-free rank-one module over the Euclidean ring \(\mathbf Z[\sqrt{-2}]\), with \(\sqrt{-2}\) acting by \(A\). It is therefore free. If \(P=(a+bA)G\) for a module generator \(G\), its height is \((a^2+2b^2)\langle G,G\rangle=10\). The height of \(G\) is even and at least four, so it must be ten, and the norm one. Thus \(P,AP\) are an **integral** basis over \(\mathbf F_2(t)\).

## Keeping the same cover and changing the elliptic curve

Use instead the previous section's modular curve reduced at 2:
\[
 \mathcal E_1:\quad Y^2+Y=X^3+X^2+t^{11}.
\]
Its section rank is **zero unless \(8\mid m\)**; when \(8\mid m\) the rank is again \(2\gcd(10,m)\). In particular both the 32 and the 1024 fields give rank zero in this case. The first full-rank field has degree 40 over \(\mathbf F_2\).

To see this, the genus-five cover has Weil polynomial \(T^{10}+32\). For degrees one through nine the 11th-power map permutes the field, hence \(\#C(\mathbf F_{2^r})=2^r+1\). Newton's identities and the constant term \(2^5\) give the polynomial. Write its ten roots as \(\beta\mu_{10}\), \(\beta=i\sqrt2\). The two elliptic eigenvalues are \(-1\pm i\), whose ratios to \(\beta\) are primitive eighth roots. By Tate's theorem on homomorphisms and semisimplicity, the rank after extending constants is the number of matches, with multiplicity, between the \(m\)-th powers of the two eigenvalue lists. The image of \(\mu_{10}\) under \(m\)-th power contains the \(m\)-th power of a primitive eighth root exactly when \(8\mid m\): their 2-primary orders are otherwise incompatible. When a match is possible its fiber has size \(\gcd(10,m)\) for each elliptic eigenvalue. For the trace-zero curve \(E_0\), the ratios are \(1,-1\) and the same count gives the original rank formula. [Tate's homomorphism theorem](https://doi.org/10.1007/BF01404549) · [Earlier 25-point modular curve](../quintic_pollock_29_20261129/FIELD.md)

More generally, for an odd prime \(p\) with even \(d=\operatorname{ord}_p(2)\), use the cover \(w^2+w=t^p\) and the trace-zero elliptic twist \(Y^2+Y=X^3+t^p\). The [hyperelliptic count](HYPER.md) gives each root of \(T^d+2^{d/2}\) with multiplicity \((p-1)/d\). The same comparison gives rank \(2(p-1)\gcd(d,m)/d\) if \(d=2\bmod4\). If \(4\mid d\) the same formula holds exactly when \(v_2(m)>v_2(d)\), and the rank is zero otherwise. Indeed after dividing by \(\beta\) the normalized roots are respectively the solutions of \(u^d=1\) or \(u^d=-1\); in the second case a root can map to 1 under \(m\)-th power exactly at that valuation threshold. Replacing \(u\) by \(-u\) accounts for the second elliptic eigenvalue. Thus for the Fermat prime 17 the full multiplicative kernel splits over \(\mathbf F_{256}\) while this elliptic twist has rank zero there; its first positive rank, 32, occurs at degree 16. This states a criterion on actual sections, in addition to the two fields of definition of torus labels.
