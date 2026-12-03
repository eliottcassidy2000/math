# When the two golden septics occur locally on a dual seven-isogeny

**PROVED.** For the 5-twisted Tate family and dual isogeny \(\psi:B_t\to A_t\) of [the rational realization](ELLIPTIC.md), there is a finite necessary and sufficient test for a rational parameter to realize the golden fiber **at every completion**. Realizing it locally means that some target point over that completion has the specified division torsor. The target points may depend on the place.

Write \(t=a/b\) in lowest terms, excluding the cusps, and put
\[
 C(a,b)=a^3-8a^2b+5ab^2+b^3.
\]
Let \(F_n\) denote the Fibonacci numbers with \(F_0=0,F_1=1\). All local tests pass exactly when both of the following hold.

1. \(a\not\equiv5b\pmod7\).
2. For every prime \(q>7\) dividing \(C(a,b)\), set \(\epsilon=(q/5)\). If \(q\equiv\epsilon\pmod7\), require \(F_{(q-\epsilon)/7}\equiv0\pmod q\).

Thus each obstructing large prime is a divisor of one explicit integer. The same tests apply to all six nonzero powers of the golden class. Equivalently, this criterion decides membership of the golden Kummer class in the \(\psi\)-Selmer group. Its image in \(\Sha(B_t)[\psi]\) decides the remaining global question.

## Away from seven

Let \(K=\mathbf Q(\sqrt5)\), \(u=(3+\sqrt5)/2\) and \(M=\mu_7\otimes\chi_5\). The class of the norm-one unit \(u\) in \(H^1(\mathbf Q,M)\) is unramified outside 5 and 7. At an unramified prime it is locally trivial unless Frobenius acts on the seven roots by a nonzero translation. The [septic return calculation](SEPTIC.md) identifies this action with multiplier one and nonzero Fibonacci residue in test 2. At 2 and 3 the multiplier is different from one. At 5, the seventh-power map on the units of \(K_5\) is bijective, since the residue group has order four and the principal units are pro-5. The root of \(u\) has norm one. The real place also has a seventh root. At each place with trivial class, the identity of the elliptic curve realizes the torsor.

Suppose now \(q>7\) gives nonzero translation. For good reduction the unramified classes lie in the local isogeny image. Indeed the finite-field Kummer sequence is onto \(H^1(\mathbf F_q,M)\) by Lang's theorem, and the smooth special-fiber points lift. At \(q\mid C(a,b)\), the argument in [the density obstruction](ELLIPTIC.md) shows that after twisting the dual map is a surjective quotient of split Tate curves on local points. This excludes the nontrivial class.

The other bad reductions are \(q\mid ab(a-b)\), disjoint from the cubic divisors. Before twisting, all three cusps give split multiplicative reduction with \(P=(0,0)\) reducing to the node. At a pole of \(t\), scale the Weierstrass coefficients \(a_i\) by \(t^{-2i}\); the specialization becomes \(Y^2-XY=X^3\). At \(t=0,1\) it is \(Y^2+XY=X^3\). In each case the discriminant valuation is seven times the positive cusp valuation and \(c_4\) is a unit. On a split Tate uniformization of period \(Q\), the lift of \(P\) to the multiplicative group satisfies \(s^7=Q^j\) with \(7\nmid j\), because its component has order seven. Bézout gives a period \(Q'\) with \((Q')^7=Q\) for the quotient. The dual on multiplicative uniformizations is consequently \(z\mapsto z^7\). After twisting, the uniformizing tori on both sides have character \(\chi_5\). The point represented by the toric unit \(u\) therefore realizes its seventh-root class. Equivalently the homomorphism of seventh-power torsors induced by uniformization identifies the two kernels. Any change of generator acts by a nonzero scalar on the local image, which is a vector subspace. This proves sufficiency at every prime other than seven.

## The additive residue at seven

Use the same cusp argument at 7 if \(t\) reduces to \(0,1,\infty\). The quadratic twist here is unramified. At each good parameter modulo 7 the marked section generates an étale subgroup of order seven on the elliptic scheme, since its reductions are distinct (the reduced point \((0,0)\) has order seven). The dual kernel after the twist is the finite flat model \(\mu_7\otimes\chi_5\). The integral norm-one torus gives a flat seventh-root torsor for the unit \(u\). It belongs to the integral Kummer image, since every torsor under the good elliptic scheme over \(\mathbf Z_7\) has a point by Lang's theorem on the special fiber and smooth lifting.

There is exactly one residue left, \(t=5+7s\). The raw discriminants of the Tate curve and its normalized Vélu quotient are respectively
\[
 t^7(t-1)^7h(t),\qquad t(t-1)h(t)^7,\qquad h(t)=C(t,1).
\]
Here \(h(5+7s)=49(-1+7s^2+7s^3)\), so their valuations are 2 and 14. The first curve has integral \(j\) (its \(c_4\) vanishes mod 7), hence so does its isogenous quotient by the monic modular polynomial. On the raw quotient \(v_7(c_4)\ge5\) and \(v_7(c_6)=7\), using \(c_4^3-c_6^2=1728\Delta\). Passing to a short model over \(\mathbf Z_7\) and dividing the coordinates by \(7^2,7^3\) lowers its discriminant valuation to two. Both minimal curves have Kodaira type II and Tamagawa number one. The unramified twist keeps these valuations and types.

The forward isogeny was normalized on the raw models. Its pullback factor on *minimal* differentials now has valuation one. Since the composite with its dual is multiplication by 7, the dual's factor is a unit. The dual kernel has no rational point besides the identity over \(\mathbf Q_7\) (cyclotomic inertia acts nontrivially). The local isogeny index formula, with equal Tamagawa numbers and equal additive special-fiber sizes, gives trivial cokernel. But the golden class itself is nontrivial here: \(D_7(x+3)-3\) is Eisenstein at 7. Thus this residue always fails. [Dokchitser and Dokchitser, local invariants under isogeny](https://arxiv.org/abs/1208.5519)

## Three outcomes for the same seven addresses

| Parameter | Local obstructions | What happens to the given class |
|---|---|---|
| \(2\) | 13 | No realization over \(\mathbf Q_{13}\) |
| \(5\) | 7 | No realization over \(\mathbf Q_7\) |
| \(6/5\) | none | Realized by the explicit infinite-order rational point |
| \(11\) | none | Nonzero class of exact order seven in \(\Sha(B_{11})\) |

For \(t=11\) the cubic value is the prime 419, with multiplier six, and the reduction at seven is good. The rational target curve has minimal coefficients \([1,-1,0,-24172042,45716064116]\). Exact 2-descent gives rank bounds \([0,0]\), with certified class and unit group in the 2-division cubic \(x^3-37x-26\) of discriminant 184360. Good reductions at 3 and 13 have orders one and fourteen, so rational torsion is trivial as well. Consequently \(A_{11}(\mathbf Q)=0\). The golden class is globally nonzero and passes all local tests. The isogeny exact sequence injects it into the Tate–Shafarevich group of the **source**, with minimal coefficients \([1,-1,0,-2342545792,-43638859389634]\) and conductor 230450. Its associated genus-one torsor has points over all completions and none over \(\mathbf Q\). The seven roots themselves specify the degree-seven kernel torsor, whose image is this genus-one torsor. [Fisher's examples and seven-isogeny descent](https://ems.press/journals/jems/articles/124)

For every prime \(p\ne7\), the obstruction at \(t=11\) remains nonzero on multiplying by \(p\) or \(2p\), and vanishes on multiplying by \(7p\). On the curve at \(6/5\), the same three operations act on actual rational targets. This gives a local-to-global distinction even after the splitting field and its seven addresses have been prescribed.

Run `gp -fq local_check.gp` from this directory to verify the discriminant identities, the additive case, the small parameters and the exact rank certificate.
