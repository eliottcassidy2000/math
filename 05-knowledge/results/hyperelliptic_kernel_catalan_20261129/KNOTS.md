# A single crossing for 8 and 9, and a quadratic lift of the 32 circuit masks

## The prime sums select knots one crossing apart

The arithmetic equalities are
\[
 2+7=9=3^2,\qquad 3+5=8=2^3,\qquad
 3\cdot5-2\cdot7=1.
\]
The sums and products have opposite signed gaps. In particular \((2+1)(7+1)=(3+1)(5+1)=24\). There are many additive representations of consecutive integers; these four primes also specify a sharp topological unit change.

**PROVED.** One crossing change takes the positive torus knot \(T(3,5)\) to \(T(2,7)\). Here is a short certificate. Write \(a,b\) for the adjacent generators of the three-strand braid group. Starting from \((ab)^5\), apply \(aba\leftrightarrow bab\) consecutively at positions 2,5,3,8,6,4 (counting from one in the current word). The result is \(a^4 b a^2 b^2 a\). Change one of the consecutive \(b\) crossings to \(b^{-1}\) and cancel. The remainder \(a^4 b a^3\) has closure equal to the closure of \(a^7 b\); destabilization gives the two-strand \(a^7\). Their respective genera are four and three by \(2g(p,q)=pq-p-q+1\), so an unchanged knot cannot give the other. The full genus drop follows directly from the two opposite unit gaps.

**CITED theorem, PROVED specialization.** In the family with the same additive condition \(2+n=(3+m)+1\), put \(n=m+2\), where \(m\ge5\) is odd and coprime to three. Feller's criterion for Gordian adjacency is \(n\le(4m+1)/3\), which here is exactly \(m\ge5\). The distance is the difference of unknotting numbers, \((m-3)/2\). Thus \(m=5\) is the **unique** one-crossing pair in this family, and lies exactly on the adjacency boundary. Conversely, imposing the opposite unit gaps on sums and products with first entries 2,3 gives \(n=m+2\) and \(2n=3m-1\), forcing \((n,m)=(7,5)\). [Feller, Theorem 3](https://doi.org/10.2140/agt.2014.14.769) · [Braid replay](knot_masks.py)

## The complex fiber, the inverse pairs, and the 32-to-one map

Consider the compact smooth curve \(C:y^2+y=x^{11}\). Over the complex numbers, completion of the square and rescaling identify its affine part with the smooth fiber of \(s^2+t^{11}=1\). Its link at the original isolated singularity is the torus knot \(T(2,11)\); its Milnor fiber is a compact genus-five surface with one boundary circle. Equivalently, the smooth projective double cover branches at the eleven roots of \(4x^{11}+1\) and at infinity. Riemann–Hurwitz gives \(g=5\). Removing the point at infinity retains its rank-ten first homology. The monodromy sends the eleven finite branch labels around a cycle (up to choice of generator), and the other sheet changes sign. Its Alexander polynomial is \(\Phi_{22}(t)=(t^{11}+1)/(t+1)\) over the integers, reducing to \(\Phi_{11}\) modulo two. [Plane-curve monodromy calculation](https://doi.org/10.1016/j.exmath.2005.01.007) · [Previous knot, winding and marked tournament distinctions](../session171_knots_information_20261103/knots/NOTE.md)

**PROVED.** Choose the negative real root as branch index zero and label its rotations by \(j\in\mathbf Z/11\). Let \(W\) be the even subsets of the eleven branch labels, with addition by symmetric difference. The identification of \(J(C)[2](\mathbf C)\) with the even partitions of the twelve branch points chooses the member omitting infinity, so \(W\cong H_1(C(\mathbf C),\mathbf F_2)\). Concretely, a subset \(S\) gives the sum of the divisor classes \([B_j-\infty]\) for its labels. The sole linear relation among all eleven classes is their full sum; an even representative is unique. The pairing in binary notation is \(|S\cap T|\bmod2\), the intersection form on the fiber. [Hyperelliptic divisor coordinates, Zarhin](https://arxiv.org/abs/1606.05252) · [Weil pairing on branch partitions, §5.2.2](https://mathweb.ucsd.edu/~eizadi/207A-14/Dolgachev-topics.pdf)

Fix an element \(\zeta\) of order eleven in \(F=\mathbf F_{1024}\). The map
\[
 \beta(S)=\sum_{j\in S}\zeta^j
\]
identifies \(W\) with the additive group of \(F\). Indeed \(2^5=-1\bmod11\) and the order of 2 is 10, so the only nonzero binary polynomial of degree at most ten vanishing at \(\zeta\) is \(1+t+\cdots+t^{10}\). This has odd weight. Under this identification branch rotation is multiplication by \(\zeta\); complex conjugation \(j\mapsto-j\) is \(\beta\mapsto\bar\beta=\beta^{32}\). The hyperelliptic sheet involution itself fixes each branch point and acts trivially on \(J[2]\).

The image and kernel of \(\beta\mapsto\beta+\bar\beta\) both equal \(k=\mathbf F_{32}\). Label its five binary coordinates by \(\theta_d=\zeta^d+\zeta^{-d}\), \(1\le d\le5\). The coefficient of \(\theta_d\) in the trace is the parity of the two branch indicators at \(\pm d\). All binary words are attained: choose one branch from every marked pair, and include index zero if needed to make the total even. Each mask has 32 lifts. In the domain the fixed subspace consists of all unions of inverse pairs, never using index zero. It is a Lagrangian: it has half the ambient dimension and the intersections of two such sets have even cardinality. Transporting the [five marked square-sum coordinates](../quintic_pollock_29_20261129/FIELD.md) to this subspace requires the same assignment of roots 2 through 6 to the difference pairs. No individual spanning path is selected by the vector-space identification.

## A missing coordinate that singles out just one mask

**PROVED.** The quadratic refinement of intersection
\[
 q(S)=\frac{|S|}{2}\pmod2
       =\operatorname{Tr}_{k/\mathbf F_2}(\beta\bar\beta)
\]
gives exactly sixteen even and sixteen odd lifts to **each** mask other than \(x=1\). All 32 lifts of \(x=1\) are odd. This is the all-ones circuit mask since \(\sum_{d=1}^5\theta_d=1\).

Indeed the polar form of half-size parity is \(|S\cap T|\bmod2\). This is also the quadratic form of the fiber's Seifert self-linking modulo two: both refinements are invariant under monodromy (pushing cycles and their positive normal push-offs forward preserves linking). Their difference is an invariant linear functional. Branch rotation acts with irreducible polynomial \(\Phi_{11}\), so that functional is zero. In the norm \(\beta\bar\beta\), each unordered pair of distinct labels contributes one period \(\theta_d\), and the diagonal contributes \(|S|=0\bmod2\). Each period has absolute trace one, since the five conjugates sum to one. Therefore the trace of the norm is \(\binom{|S|}{2}\bmod2=q(S)\).

The 32 lifts of \(x=\beta+\bar\beta\) are \(\beta+u\) for \(u\in k\), and
\[
 q(\beta+u)=q(\beta)+\operatorname{Tr}_{k/\mathbf F_2}((x+1)u).
\]
This is balanced whenever \(x\ne1\) by nondegeneracy of the finite-field trace. At \(x=1\) the polynomial \(X^2+X+\beta\bar\beta\) is irreducible over \(k\): its two roots are exchanged, since no fixed element has relative trace one. The Artin–Schreier criterion gives \(q(\beta)=1\). The resulting census is **496 even and 528 odd** homology classes, including the zero class among the even. In particular the zero-mask Hamiltonian necklace at 32 has both refinements equally often. At the preceding [six-vertex selector](../quintic_pollock_29_20261129/FIELD.md), only the 15-path reading pools unbalanced fibers: 16 even and 48 odd lifts across the two constant masks. Each of the 33-, 41- and 43-path readings has 160 lifts of each parity. The refinement is defined on the knot homology lift.

The same relative-norm argument works for any odd prime \(p=2g+1\) for which 2 generates \((\mathbf Z/p)^\times\), using \(T(2,p)\), \(F=\mathbf F_{2^{2g}}\), and \(k=\mathbf F_{2^g}\). Each nonexceptional mask has \(2^{g-1}\) lifts of each parity; all \(2^g\) lifts of \(x=1\) are odd. The generator hypothesis matters. For example at \(p=7\) the full roots and the inverse-pair labels both already lie in \(\mathbf F_8\); \(\Phi_7\) is a product of two reciprocal cubics over \(\mathbf F_2\).

## Why 33 acts on these 32-element spaces

**PROVED.** The centralizer of the branch rotation in the linear group preserving \(q\) is the norm-one subgroup \(U\subset F^\times\) of order 33. An operator commuting with multiplication by \(\zeta\) must be multiplication by a scalar \(a\), since \(\zeta\) generates the field as a binary algebra. As \(N(\beta)\) runs through \(k\), preservation of \(\mathrm{Tr}(N(\beta))\) implies \(N(a)=1\). The spaces \(u k\) for \(u\in U\) are the 33 distinct one-dimensional \(k\)-subspaces of \(F\), since \(U\cap k^\times=1\). They partition the nonzero homology classes and are all Lagrangian. Each contributes fifteen nonzero even classes and sixteen odd classes. Each is the fixed axis of \(\beta\mapsto u^2\bar\beta\). The eleven branch reflections obtained by composing conjugation with branch rotations supply eleven axes, and the norm-one scalars give two further translates of that eleven-element family.

The [characteristic-two model](HYPER.md) gives \(J(\mathbf F_2)=C_{33}\) and the Frobenius characteristic polynomial \(X^{10}+32\). There is a marked arithmetic realization of the above scalar action. Modulo either prime \(\ell=3,11\) the polynomial becomes the separable \(X^{10}-1\) and the eigenlines for 1 and 2 are distinct. The Weil pairing on the \(\ell\)-torsion identifies these two lines as dual to each other with values in \(\mu_\ell\): Frobenius raises the pairing to the second power, so eigenvalues can pair nontrivially only when their product is 2, and the pairing is nondegenerate. Choose a generator on the eigenvalue-2 line at both primes. Together they supply a 33-torsion point \(D\), and \(P\mapsto e_{33}(P,D)\) identifies the rational group with \(\mu_{33}=U\subset F\). Changing the marked generator changes the identification by an invertible power map. The 1024 complex mod-two homology classes are distinct from the geometric 2-torsion of the reduction, whose 2-rank is zero.

## The rational torsion of this genus-five fiber

**PROVED.** Over \(\mathbf Q\), the full rational torsion of \(J(C)\) is \(C_{11}\). For \(P=(0,0)\), the divisor of \(y\) is \(11(P-\infty)\), since \(y(y+1)=x^{11}\) and \(x\) is a local parameter at \(P\). The class \(P-\infty\) is nonzero: a function with one simple pole would give a degree-one map to the projective line on a positive-genus curve. Hence the class has order eleven.

For the upper bound the curve has good reduction at 2 and 7: the chart at infinity with \(u=1/x,v=y/x^6\) has equation \(v^2+u^6v=u\), smooth at its unique infinite point. The affine chart is smooth at both primes by the partial derivatives. For \(p=2,7\), the residue \(p\bmod11\) has order ten. At each degree \(d=1,\ldots,9\), the map \(x\mapsto x^{11}\) permutes the residue field, giving \(p^d+1\) curve points. The Frobenius polynomial in genus five is therefore \(X^{10}+p^5\) by Newton's identities and the constant term. The two Jacobian orders are 33 and 16,808. Prime-to-residue-characteristic torsion injects under good reduction, so the odd rational torsion has order dividing eleven: reduction at 2 first leaves only primes 3,11 and reduction at 7 removes 3. The finite branch polynomial \(4x^{11}+1\) is irreducible over \(\mathbf Q_2\) because any root has valuation \(-2/11\), forcing ramification index divisible by 11 in its root field. Thus rational Galois permutes the eleven finite branch points transitively, and the even-subset description has no nonzero invariant. This excludes rational 2-torsion and finishes the calculation. It computes the torsion subgroup; the Mordell–Weil rank over \(\mathbf Q\) is a separate invariant. [General odd-degree torsion setting, Bekker–Zarhin](https://arxiv.org/abs/2101.03114)

Run `python3 -B knot_masks.py` for the crossing and the entire 1024-element quadratic-fiber census.

The same torsion argument works for the symmetric Fermat quotient \(C_\ell:y^2+y=x^\ell\) for **every odd prime** \(\ell\). Put \(g=(\ell-1)/2\). At every odd prime \(p\) primitive modulo \(\ell\), the same permutation and Frobenius proof gives \(\#J(C_\ell)(\mathbf F_p)=p^g+1\). For any odd prime \(r\ne\ell\), choose a prime \(p\) primitive modulo \(\ell\) with \(p=1\bmod r\) by CRT and Dirichlet's theorem. The reduced group has order 2 modulo \(r\), so excludes rational \(r\)-torsion. Among the lifts of a primitive residue \(a\bmod\ell\) to \(\ell^2\), precisely one solves \(a^g+1=0\bmod\ell^2\) by its nonzero derivative. Choose a prime in a different lift to rule out divisibility of the rational torsion order by \(\ell^2\). The valuation \(-2/\ell\) of the branch roots rules out rational 2-torsion as before. The divisor of \(y\) supplies order \(\ell\). This gives an elementary good-reduction proof of the rational torsion formula in this symmetric family of the classical Fermat-quotient theory. [Gross and Rohrlich](https://doi.org/10.1007/BF01403161)

## What actually grows over the real quintic

**CITED inputs, PROVED consequences.** With \(L=\mathbf Q(\zeta_{11}), K=L^+\), the complete characteristic-zero counts for the genus-five curve and its Jacobian are

| Object | Over \(\mathbf Q\) | Over \(K\) | Over \(L\) |
|---|---|---|---|
| \(J(C)\) | \(C_{11}\) | \(C_{11}^2\) | \(C_{11}^3\) |
| Mordell–Weil rank of \(J(C)\) | 0 | 0 | 0 |
| \(C\) itself | Three points | The same three | The same three |

Under the rational substitution \(u=-y,v=-x\) the equation becomes \(v^{11}=u(1-u)\). It is the symmetric quotient of the Fermat curve \(A^{11}+B^{11}=1\) by \((A,B)\mapsto(\zeta A,\zeta^{-1}B)\), using \(u=A^{11},v=AB\). Faddeev's rank-zero result for exactly this quotient is given in Gross–Rohrlich, §§4,7 and in Tzermias, p. 27. The rank six of the full degree-eleven Fermat Jacobian comes from the other factors. For this quotient, Coleman, Greenberg and Kurihara give \(J(L)_{\mathrm{tors}}=\ker(\lambda^3)\), with \(\lambda=\rho-1\) and \(\rho(x,y)=(\zeta x,y)\). [Gross–Rohrlich](https://doi.org/10.1007/BF01403161) · [Tzermias, the three rank-zero quotients](https://www.impan.pl/shop/en/publication/transaction/download/product/83103) · [Tzermias, explicit cyclotomic torsion input above Proposition 2.2](https://doi.org/10.1023/A:1000189330893)

To see that rank zero persists, \(V=J(L)\otimes\mathbf Q\) is naturally an \(L\)-vector space: \(1+\rho+\cdots+\rho^{10}=0\) on the Jacobian as the pullback of the pushforward to the genus-zero quotient parametrized by \(y\). Galois acts semilinearly because \(\sigma_a\rho\sigma_a^{-1}=\rho^a\). Ordinary Galois descent for vector spaces gives \(V=L\otimes_\mathbf Q V^{\mathrm{Gal}}\). Since \(V^{\mathrm{Gal}}=J(\mathbf Q)\otimes\mathbf Q=0\) (also by averaging a rational multiple over the group), the claim follows.

For the torsion, the cyclotomic action on rational first homology has dimension one over \(L\), so \(\deg(\lambda)=N_{L/\mathbf Q}(\zeta-1)=11\). Each step in the filtration by \(\ker(\lambda^j)\), \(1\le j\le3\), has order eleven. Since 11 is a unit multiple of \(\lambda^{10}\) in the cyclotomic integer ring, these groups have exponent eleven. The first layer is rational, generated by the class of \((0,0)-\infty\). For layer \(j\), multiplication by \(\lambda^{j-1}\) identifies it with the first layer as an additive group. Under \(\sigma_a\), \(\lambda\) conjugates to \((1+\lambda)^a-1\equiv a\lambda\bmod\lambda^2\), so the character on this layer is \(a^{-(j-1)}\). The group of order ten acts semisimply in characteristic eleven. Complex conjugation therefore fixes the first and third characters and reverses the second. This gives exactly the two copies of \(C_{11}\) over the real quintic.

Finally, every rational divisor class has a unique reduced hyperelliptic representative \(D-\deg(D)\infty\), with \(\deg(D)\le5\), omitting infinity and containing no hyperelliptic conjugate pair (including double ramification points). For \(P=(0,0)\) and \(P'=(0,-1)\), the eleven classes are already represented in reduced form by the empty divisor or by \(jP,jP'\) for \(1\le j\le5\). A noncuspidal closed point of degree at most five would give a Galois-orbit divisor. If it contains no conjugate pair, it is reduced and cannot equal any member of this list. If it does contain a conjugate pair, the entire orbit is stable under the sheet involution and is partitioned into pairs, except when the orbit consists of finite branch points. The finite branch orbit has degree eleven. Thus all noncuspidal closed points of degree at most five have even degree and are full hyperelliptic fibers over closed abscissas of half the degree. It follows that \(C(\mathbf Q)=\{\infty,P,P'\}\), and that C acquires no new points over **any cubic or quintic field**. In particular the same real quintic enlarges \(X_1(11)(\mathbf Q)\) from 5 to 25, enlarges the genus-five Jacobian from 11 to 121, and leaves the three points of its curve in place. [Hyperelliptic divisor arithmetic](https://arxiv.org/abs/1606.05252) · [Earlier elliptic-field calculation](../quintic_pollock_29_20261129/FIELD.md)

The [integral K3 height construction](MASKS.md) gives an additional realization of the binary quadratic form: its marked elliptic sections recover \(\mathrm{Tr}(\beta^{33})\) from their heights. These sections and the branch divisors have different arithmetic orders.

## A geometric criterion for the Fermat primes

**PROVED.** Let \(m=2g+1\ge3\) be odd, and let \(C_m:y^2+y=x^m\) in characteristic two, over the algebraic closure. With infinity as origin for the embedding in its Jacobian, the number of **affine curve points** of order \(m\) is
\[
 \begin{cases}
  2(m-1)^2,&m-1\text{ is a power of two},\\
  2,&\text{otherwise}.
 \end{cases}
\]
In the first case put \(q=m-1\). The qualifying abscissas are exactly \(\mathbf F_{q^2}\), and both points above each are already rational over that same field. In the second case the only points are the two above zero. Among odd primes the first case is precisely the Fermat primes. The first two exceptional packets have 8 and 32 affine points, for \(m=3,5\), respectively. The assertion counts points of the curve satisfying an order condition *in its Jacobian*.

The map to the \(x\)-line is separable and branched only at infinity, with a pole of odd order \(m\) in its Artin–Schreier equation. Equivalently the smooth odd-degree hyperelliptic model has genus \(g\) and pole orders 2 and \(m\) at infinity for \(x,y\). The affine coordinate ring is regular and its elements have a unique expression \(A(x)+B(x)y\). These two terms have different pole parity whenever both are present. Thus a function with divisor \(m(P-\infty)\) must, after normalization, have the form \(y+f(x)\) with \(\deg f\le g\). The existence of this function for some \(P=(a,b)\) is equivalent to
\[
 f(x)^2+f(x)=x^m+(x+a)^m .
\]
Indeed elimination of \(y\) gives exactly the monic polynomial \((x+a)^m\) for the intersection. Choosing between \(f\) and \(f+1\) supplies the two points. Any order dividing \(m\) here equals \(m\), since the pole semigroup has no positive odd element below \(m\).

Write \(2^s\) for the highest binary place of \(m\). If \(m>2^s+1\), the binary support of \(e=2^s+1\) is contained in that of \(m\). The coefficient of \(x^e\) on the right is \(a^{m-e}\), by expanding the binomial as a product at its occupied binary places. The coefficient on the left must vanish because \(e>g\) is odd. Hence \(a=0\), and the two constant choices of \(f\) work.

If \(m=q+1\) for \(q=2^s\), the right side is \(a x^q+a^q x+a^{q+1}\). The coefficient of \(x\) fixes the linear coefficient of \(f\); each intervening power of two forces the next coefficient by squaring. Comparison at degree \(q\) therefore gives \(a=a^{q^2}\). Conversely for such \(a\) take
\[
 f(x)=\sum_{j=0}^{s-1}(a^q x)^{2^j}+c,\qquad c^2+c=a^{q+1}.
\]
The sum telescopes. The norm \(a^{q+1}\) belongs to \(\mathbf F_q\) and has absolute trace zero in \(\mathbf F_{q^2}\), so both choices of \(c\) and both ordinates lie in \(\mathbf F_{q^2}\). Every element of that field occurs as an abscissa, proving the asserted exact field as well as the count.

For every odd \(m\) outside the power-of-two-plus-one case, this also determines the **geometric characteristic-zero packet**. Good reduction at 2 injects the entire geometric \(m\)-torsion, and the Abel–Jacobi embedding with the integral marked infinity is compatible with reduction. The two rational points above zero already have order \(m\) in characteristic zero, by the same pole-semigroup argument. They exhaust the geometric packet. In particular for \(m=11\) every class in \(J(\mathbf Q(\zeta_{11}))\) has exponent eleven by the cyclotomic calculation above. The only affine points of the curve over this full degree-ten field are still \((0,0),(0,-1)\). [Comparison to odd-order torsion packets in characteristic zero](https://arxiv.org/abs/2101.03114)

## The characteristic-zero packet and the golden ordinates at five

**PROVED.** On the same curve over \(\overline{\mathbf Q}\), the affine order-\(m\) count for every odd \(m\ge3\) is **8 at three, 12 at five, and 2 at every \(m\ge7\)**. Thus the geometric characteristic-two exception for Fermat-type degrees can be much larger than its characteristic-zero counterpart.

Indeed replace \(y\) by \(w=y+1/2\), so \(w^2=x^m+1/4\). The same Riemann–Roch argument gives
\[
 h(t)^2=a^m P_m(t)+1/4,\qquad P_m(t)=t^m-(t-1)^m,
\]
whenever a nonzero abscissa \(a\) qualifies, on setting \(t=x/a\). Conversely such a square gives both ordinates by changing its sign. At a finite critical point one has \(t/(t-1)=\xi\), with \(\xi\ne1\) running through the \((m-1)\)-th roots of unity. This gives all \(m-2\) distinct critical points, each simple, with values
\[
 P_m\bigl(\xi/(\xi-1)\bigr)=(\xi-1)^{1-m}.
\]
A fixed critical value can occur at **at most two** critical points, since it fixes \(|\xi-1|\) on the unit circle. A polynomial square of degree \(2g\) would need \(g\) distinct critical points at value zero: higher root multiplicity would contradict simplicity of the derivative's roots. This excludes all nonzero abscissas for \(g\ge3\). The two rational points above zero qualify as before.

At \(m=5\) the only pair with equal critical value comes from \(\xi=i,-i\), for which the value is \(-1/4\). Thus \(a^5=1\). The two double roots exhaust the quartic, so each such abscissa works. The ten extra points have fifth-root-of-unity abscissas and golden ordinates \((-1\pm\sqrt5)/2\); the entire packet of twelve is already defined over \(\mathbf Q(\zeta_5)\). At \(m=3\) the sole critical value is \(1/4\) from \(\xi=-1\), giving \(a^3=-1\) and two ordinates per abscissa. Together with the points above zero this gives all eight nonidentity points of elliptic 3-torsion.
