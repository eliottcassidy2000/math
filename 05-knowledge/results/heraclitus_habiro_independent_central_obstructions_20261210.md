# Independent central obstructions on the actual Habiro scalar chart

Let $p$ be odd. Use the ordinary characteristic-$p$ scalar affine $X$ and the character comparison $\kappa_1$ of [Fermat's actual-chart Heisenberg obstruction](https://github.com/eliottcassidy2000/math/commit/d61f62afe512976f8d49ff2760139a48f7193b77). Write $K=\ker\kappa_1$. We do not compute $K$ or identify the absolute geometry. The new point is that the central defects can be made independent and persist through **every nonzero central quotient of one marked torsor**, rather than just occurring in a list of unrelated Heisenberg examples.

## Arbitrary rank, with no dependence on the choice of arithmetic lifts of the marks

Assume $K$ is finite-dimensional. Choose one character $\psi\notin K$. For a prescribed $m$, choose distinct primes $q_1,\ldots,q_m$ in the Chebotarev class used by Fermat: $q_i\ne p$, $q_i\equiv1\pmod p$, the characters in $K$ are zero on $G_{\mathbb Q_{q_i}}$, and $\psi$ has nonzero unramified restriction there. Let $\chi_i$ be a conductor character ramified just at $q_i$. On the selected divisors,
\[
 \bigl.(\chi_i\smile\psi)\bigr|_{G_{\mathbb Q_{q_j}}}
   =0\ (i\ne j),\qquad
 \bigl.(\chi_j\smile\psi)\bigr|_{G_{\mathbb Q_{q_j}}}\ne0.
\]
For $i\ne j$ the two unramified marks are locally proportional, so the cup vanishes (odd $p$). For $i=j$ the cup is the obstruction class of the Heisenberg group law, nonzero by the tame inertia/Frobenius commutation argument in the linked proof. All these local values survive replacing any mark by another with the same scalar image, since the differences lie in $K$. Consequently these $m$ cup classes are independent even modulo the span of all cup products with one factor in $K$. Their scalar images in étale degree two vanish.

For a simultaneous group-level witness, use $V=\mathbb F_p^m$ and the group
\[
 (u,b,z)(u',b',z')=(u+u',b+b',z+z'+b'u),
 \quad u,z\in V,\quad b\in\mathbb F_p.
\]
Its central kernel under quotient to $V\oplus\mathbb F_p$ is $V$, and its commutator pairing is $b'u-bu'$. It has exponent $p$. On the affine, the marked quotient $(\kappa_1\chi_1,\ldots,\kappa_1\chi_m,\kappa_1\psi)$ lifts by the same central-obstruction argument, since $H^2_{\rm et}(X,V)=0$ by affine Artin–Schreier componentwise. Take any such marked scalar lift. If $L$ is a proper subspace of the center, pick $j$ with $e_j\notin L$. At $q_j$ the inertia image in the abelian quotient is a nonzero multiple of $(e_j,0)$ and the unramified last coordinate is nonzero. Commutators of all lifts therefore have nonzero image in $V/L$, which is impossible in an arithmetic exponent-$p$ lift at $q_j$. Thus even the quotient by $L$ cannot come from arithmetic. This proof also works if $X$ is disconnected because it uses marked torsors and their quotients.

## Consequence if the comparison is injective on characters

If $X$ is connected and $K=0$, use the surjection $\rho:P=\pi_1^{\rm et}(X)^{(p)}\twoheadrightarrow A=G_{\mathbb Q}^{(p)}$ established in Fermat's note, and put $N=\ker\rho$. Each arithmetic cup used above is inflated from a cup on $A$. Independence on $G_{\mathbb Q}$ implies independence on $A$, without needing inflation to be injective on all of $H^2(A,\mathbb F_p)$. The cups on $A$ pull back to zero on $P$: the scalar marked lift is a monodromy homomorphism to the indicated finite $p$-group, hence factors through $P$ and kills its central lifting obstruction there. By the continuous Hochschild–Serre five-term sequence, the kernel of $H^2(A,\mathbb F_p)\to H^2(P,\mathbb F_p)$ is the image of $H^1(N,\mathbb F_p)^A$ under transgression. It contains these arbitrarily large independent sets. In particular $N$ cannot be topologically normally generated in $P$ by finitely many elements: invariant characters of $N$ would then be determined by their values on any finite set of such generators.

The condition $K=0$ is needed for that surjection and kernel conclusion; finite $K$ suffices for the independent marked central obstruction. If $K$ is infinite-dimensional the comparison already loses infinitely many independent characters.
