# The ten lifts of the eleven-kernel generate a genus-five half-Jacobian

**PROVED with finite-exact divisor certificates.** Over \(\mathbf F_2\) take the smooth completion \(C\) of \(y^2+y=x^{11}\), with its single point \(\infty\) at infinity. This is a hyperelliptic curve of genus five. Each of the five torus inverse-pair coordinates \(t=z+z^{-1}\), \(z\in\mu_{11}\setminus\{1\}\), is defined over \(\mathbf F_{32}\). In the hyperelliptic double cover it acquires two points precisely over \(\mathbf F_{1024}\). The ten resulting actual divisor classes \([P-\infty]\) are five pairs of negatives: one from each pair gives a basis of the entire subgroup \((\mathbf Z/33)^5\) on which the 32-power Frobenius acts by negation. A second orbit, also specified by five square-sum circuit bits, supplies a basis of the ordinary rational half. Together they generate the full group \((\mathbf Z/33)^{10}\).

The starting kernel is the eleventh-root kernel of the [Catalan monomial map](../catalan_carmichael_torus11_runner_20261129/README.md). The map to the curve is an extra construction. Five inverse pairs as a set do not by themselves imply the divisor-basis assertion. The [five-contact reading](../quintic_pollock_29_20261129/FIELD.md) provides the established ordering of those five coordinates as well as a different elliptic trace test to compare with the new cover.

## The hyperelliptic cover and its two rational groups

More generally, let \(\ell\) be an odd prime with even \(t=\operatorname{ord}_\ell(2)\), put \(q=2^{t/2}\), and consider \(C_\ell:y^2+y=x^\ell\). The Artin–Schreier genus formula for one pole of odd order gives \(g=(\ell-1)/2\). The hyperelliptic involution is \((x,y)\mapsto(x,y+1)\), which induces \([-1]\) on the Jacobian since the two points above each finite abscissa sum to \(2\infty\) in divisor class. [Lauder and Wan, Artin–Schreier curves](https://people.maths.ox.ac.uk/lauder/papers/LWASNov21.pdf)

Write \(F\) for 2-power Frobenius. Then the numerator of the zeta function is
\[
 L_\ell(T)=(1+qT^t)^{(\ell-1)/t}.
\]
Here is an elementary way to get the counts entering that identity. For \(1\le j<t\), raising to the \(\ell\)-th power permutes \(\mathbf F_{2^j}\), so the sum of the nontrivial trace character over \(x^\ell\) vanishes. At \(j=t\), partition the nonzero field elements into \(q+1\) lines \(u\mathbf F_q^\times\). Exactly \(\ell\) of these lines have \(u^\ell\in\mathbf F_q\), by the cyclic quotient group and \(q=-1\bmod\ell\). On each such line the trace character is identically 1. On every other line its sum is \(-1\): apply the relative trace and use that \(\ell\) is coprime to \(q-1\). Including \(x=0\) gives the full character sum \((\ell-1)q\). Therefore \(C_\ell\) attains the Hasse–Weil maximum over \(\mathbf F_{q^2}\). Each Frobenius eigenvalue has \(t\)-th power \(-q\). The vanishing of its first \(t-1\) power sums shows by finite Fourier inversion that the \(t\) possible eigenvalues have equal multiplicity. Frobenius is semisimple, so \(F^t=[-q]\) as an endomorphism. These are classical maximality and zeta-function mechanisms. [Maximal curves and Frobenius, Garcia et al.](https://ime.unicamp.br/sites/default/files/pesquisa/relatorios/rp-2001-19.pdf)

In particular
\[
 J_\ell(\mathbf F_{q^2})=J_\ell[q+1]\cong(C_{q+1})^{2g},\qquad
 \ker(F^{t/2}-1)\cong\ker(F^{t/2}+1)\cong(C_{q+1})^g .
\]
For the second assertion both kernels lie inside the first group. The endomorphism \(F^{t/2}\) there squares to 1. Its two idempotents split the module since \(q+1\) is odd. Its characteristic polynomial over characteristic zero is \((X^2+q)^g\). Modulo every prime dividing \(q+1\), both eigenspaces therefore have dimension \(g\). The idempotent summands over each prime-power factor of \(q+1\) are free of these same ranks. On the Kummer quotient \(J/\{\pm1\}\), a pair descends to \(\mathbf F_q\) precisely when its class belongs to one of these two summands. A mixed sum with both components nonzero first needs the quadratic extension over \(\mathbf F_q\).

For \(\ell=11\) this yields \(g=5\), \(t=10\), \(q=32\), \(L=1+32T^{10}\) and \(\#C(\mathbf F_{1024})=1345\). All point groups discussed here are finite. The five and ten in the group decompositions measure torsion generators, whereas genus is the dimension of the Jacobian.

## The torus abscissas, with their signs restored

Still for \(\ell=11\), write \(\theta_j=z^j+z^{-j}\). Each nontrivial period has absolute trace 1 in \(\mathbf F_{32}\), because the five squarings run through every residue modulo 11 up to sign and \(\sum_{j=1}^{10}z^j=1\). For \(x=\theta_1\), the expansion \(x^{11}=\theta_9+\theta_7+\theta_5\) therefore has trace 1. Over \(\mathbf F_{32}\) the equation \(y^2+y=x^{11}\) is insoluble; 32-power Frobenius exchanges its two lifts. This trace argument works whenever 2 is primitive modulo \(\ell\). Expanding \((z+z^{-1})^\ell\), the two outer terms cancel. The remaining terms pair into \(2^{\operatorname{popcount}(\ell)-1}-1\) nontrivial periods, with multiplicities, each of trace one. This count is odd.

The two covers above each of the five abscissas at 11 can be explicitly identified. Put
\[
 P(z)=\left(x,\ z/x+x^2+x^3+x^4\right),\qquad x=z+z^{-1}.
\]
Indeed \(z/x\) has Artin–Schreier value \(x^{-2}\). The Artin–Schreier value of the correcting polynomial is \(x^{11}+x^{-2}\), by reduction using \(x^5+x^4+x^2+x+1=0\). Thus \(P(z^{-1})=\iota P(z)\) and \(P(z^2)=F P(z)\). All ten points are distinct. In particular their divisor classes \(D(z)=[P(z)-\infty]\) are on the negative half. A nontrivial root first lies over degree ten and its abscissa first over degree five. The hyperelliptic lift has exactly the same first fields.

## Which circuit masks produce a group basis?

Write \(c_i\) for the five retained circuit bits in the Frobenius order of square-root labels \(2,3,5,4,6\). Set \(x(c)=\sum c_i\theta_{2^i}\). Write \(Q(x)=\operatorname{Tr}(x^3+x)\) for the earlier elliptic selector and \(B(x)=\operatorname{Tr}(x^{11})\) for the genus-five selector. The cubic Boolean function satisfies
\[
 B(x+1)+B(x)=1+Q(x),\qquad B(x)=\operatorname{Tr}(x)+Q(x^{11}).
\]
For the first identity expand the eleventh power. The degree-ten and degree-nine trace terms cancel because \(x^{10}\) and \(x^9\) are conjugate powers modulo 31, and the three linearized terms have trace \(\operatorname{Tr}(x)\). The second follows from \(x^{33}=x^2\). Consequently complementary masks exchange the ordinary and twisted genus-five fibers exactly when the traced tetrahedral value in the [elliptic period basis](../quintic_pollock_29_20261129/QUINTIC.md) is integral. The six-vertex path count detects this switch at 15 and 43.

For a nonconstant mask, choose either lift above its field element, form \(D=[P-\infty]\), and generate \(D,FD,\dots,F^4D\). Signs chosen independently do not change the generated subgroup. Each row represents all five rotations. The index is in its *own* sign half, of order \(33^5\).

| Support representative | Six-site paths | \(F^5D\) | Index |
|---|---:|---|---:|
| \(\{0\}\) | 33 | \(-D\) | 1 |
| \(\{0,1\}\) | 41 | \(D\) | 11 |
| \(\{0,2\}\) | 43 | \(-D\) | 3 |
| \(\{0,1,2\}\) | 41 | \(D\) | 11 |
| \(\{0,1,3\}\) | 43 | \(D\) | 1 |
| \(\{0,1,2,3\}\) | 33 | \(-D\) | 1 |

In particular the first and fifth rows give ten divisor classes generating all of \(J(\mathbf F_{1024})\). For the fifth row an explicit ordinate is \(1+\theta_1^3\), at \(x=\theta_1+\theta_2+\theta_8\). Under a choice of the primitive root, the first row gives all of the marked torus lifts above. Multiplication by 3 followed by projection to the Frobenius eigenvalue 2 produces an honest isomorphism from \(\mu_{11}\) to that one Jacobian eigenline: squaring on the source maps to doubling on the target, and 2 generates \((\mathbf Z/11)^\times\). The map before projection spans five independent eleven-directions.

At \(x=0\), a point class has order 11. At \(x=1\) it has order 33. They are the only two constant masks and both give six-vertex height 15. Over \(\mathbf F_2\), the curve and its constant twist each have three rational points, and the two Jacobians each have 33 rational points. The rational point differences on the curve generate a group of order 11, and on the twist a group of order 33. Over the quadratic extension the twists are identified by shifting \(y\) by a root of \(u^2+u=1\), which exchanges the two Frobenius signs.

### Finite-exact divisor proof

Use the field \(\mathbf F_2[z]/(1+z+\cdots+z^{10})\). Given a candidate relation \(\sum a_jD_j=0\), replace negative terms by conjugating the corresponding points under \(\iota\), and let \(d=\sum|a_j|\). In the six nonconstant rows the five abscissas are distinct. A relation holds exactly when a nonzero element of \(L(d\infty)\) vanishes to order at least \(|a_j|\) at every marked point. The coordinate ring of the affine smooth curve is free over \(\mathbf F_{1024}[x]\) on \(1,y\). Its monomials \(x^k,x^ky\) have distinct pole orders \(2k,2k+11\). Those of order at most \(d\) give the entire basis. At finite points \(x-x_j\) is a local parameter, and successive coefficients of \(y\) follow directly from \(y^2+y=x^{11}\). Thus a small matrix over the stated field decides every relation by its nullity. For the constant masks one tests a single point with multiples 3, 11 and 33.

The signs determine the projection polynomial \(F^5-\varepsilon\), \(\varepsilon=\pm1\).
For the 11-part put \(D_{11}=3D\). Each of the five roots \(r^5=\varepsilon\bmod11\) is simple. The \(r\)-projection is nonzero exactly when \(\sum_{j=0}^4r^{-j}F^jD_{11}\ne0\). Every 11-projection is present in each row except that both height-41 rows lose the \(r=3\) line. For the 3-part put \(D_3=11D\). Over \(\mathbf F_3\), the polynomial factors into the linear factor \(F-\varepsilon\) and an irreducible quartic (3 has order four modulo 5). The linear component is detected by \(\sum_{j=0}^4\varepsilon^jF^j D_3\), the quartic component by \((F-\varepsilon)D_3\). Both are present in each row except that the height-43 two-element row loses the linear component. Each eigenspace occurs with multiplicity one, which proves the indices in the table. Run [hyper_divisors.py](hyper_divisors.py) for the complete exact linear algebra and both constant tests.

## What changes for the Fermat primes

For \(q=2^m\), the nontrivial inverse pairs in the norm-one group \(\mu_{q+1}\subset\mathbf F_{q^2}\) give exactly the nonzero abscissas \(x\in\mathbf F_q\) for which \(\operatorname{Tr}(1/x)=1\). This follows by solving \(Z^2+xZ+1=0\), after scaling by \(x\); its Artin–Schreier obstruction is \(\operatorname{Tr}(1/x^2)=\operatorname{Tr}(1/x)\). On \(C_{q+1}:y^2+y=x^{q+1}\), such an abscissa has a nonsplit hyperelliptic fiber precisely if \(\operatorname{Tr}(x)=1\).

The exact number of inverse pairs satisfying both conditions is **one quarter of the point count of a second elliptic curve**
\[
 A:\quad v^2+v=u+1/u,\qquad N_m=\#A(\mathbf F_q)/4.
\]
Indeed with \(\chi\) the additive trace sign, expand \(4N_m=\sum_{u\ne0}(1-\chi(u))(1-\chi(1/u))\). This gives \(q+1+\sum_{u\ne0}\chi(u+1/u)\). The two simple poles give genus one and one rational point each; counting both gives this very expression for \(\#A\). At \(q=2\), \(\#A=4\) gives \(a_1=-1\). The Frobenius recurrence \(a_{2m}=a_m^2-2\cdot 2^m\) computes \(N_{2m}\) exactly. For the five classical Fermat primes \(q+1=3,5,17,257,65537\) the counts of nonsplit fibers among all inverse pairs are respectively
\[
 1/1,\quad 2/2,\quad 4/8,\quad 72/128,\quad 16272/32768.
\]
The toric lifts of *every* one of these pairs still need \(\mathbf F_{q^2}\). It is the attached hyperelliptic lift that sometimes splits earlier. The formula applies to composite \(q+1\) too if roots of all orders dividing \(q+1\) are included.

## A torus knot action on the same curve

On the characteristic-zero lift put \(w=2y+1\). The affine complex curve is \(w^2-4x^{11}=1\), the weighted-homogeneous Milnor fiber for the \((2,11)\) torus knot, with one end and genus five. A circuit of the smoothing parameter gives \(h:(x,w)\mapsto(\zeta_{11}x,-w)\) by weighted rescaling. On the differentials \(x^jdx/w,\ 0\le j<5\), its eigenvalues are \(-\zeta_{11}^{j+1}\); including the conjugates gives characteristic polynomial \(\Phi_{22}\). The genus-five cover, the ten-dimensional first homology, and the two affine variables measure distinct things. [Milnor, *Singular Points of Complex Hypersurfaces*](https://books.google.com/books?id=cuAAFbBYlSsC)

In the integral equation the same automorphism is \((x,y)\mapsto(\zeta_{11}x,-y-1)\). It reduces to an automorphism of exact order 22 in characteristic two. Frobenius intertwines it by \(Fh=h^{13}F\): the multiplier squares on the \(x\)-coordinate and preserves the \(y\)-involution. Since \(13^5=-1\bmod22\), Frobenius exchanges \(h\) and \(h^{-1}\) at degree five and fixes \(h\) at degree ten. Thus the field jump of the torus kernel also occurs on the actual knot monodromy. Its characteristic polynomial and the arithmetic Frobenius polynomial \(X^{10}+32\) describe different operators.
