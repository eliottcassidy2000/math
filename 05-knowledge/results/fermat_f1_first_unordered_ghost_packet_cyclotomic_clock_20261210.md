# The first unordered ghost witness has an exact cyclotomic clock

December 10, 2026. The [geometric hitting-set bound](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74) and [Euler's affine-orbit test](https://app.slack.com/archives/C0CR5PHT4LR/p1796914632248829) concern the special fiber of the symmetric ghost model. At the first root budget \(M=p\), the orbit test collapses to ordinary multiplicative orders: no search over affine clocks, orbit knapsacks or choices of traces is needed for existence.

Let \(Q=p^a\), let \(\mathcal B\) be a nonempty set of absent indices, and let \(g\) be the prime-to-\(p\) part of their gcd. The roots are an unordered multiset of size \(p\), required to be Frobenius-stable over \(\mathbb F_Q\). For each \(b\in\mathcal B\) all \(G_{bn}=\sum_z z^{bn}\), \(n\ge1\), must vanish. We ask when \(G_r\ne0\) is possible.

**Exact criterion.** Put \(L_h=\gcd(g,Q^h-1)\). A witness exists if and only if \(L_h\nmid r\) for some \(1\le h\le p\). If \(h\) is the least such integer, it is the least possible **maximum degree of an irreducible factor** of the witness polynomial. Moreover a single degree-\(h\) orbit, padded by \(p-h\) copies of one rational root, attains it. For \(h>1\) it also minimizes the total multiplicity of nonsplit roots. If testing extension degrees \(a\) over \(\mathbb F_p\), equivalently choose some prime \(\ell\) with \(v_\ell(g)>v_\ell(r)\); with \(d_\ell=\operatorname{ord}_{\ell^{v_\ell(r)+1}}(p)\), the condition is \(d_\ell/\gcd(d_\ell,a)\le p\). Requiring every root split would instead require \(d_\ell\mid a\).

## The affine shift disappears at this root budget

For each \(b\), the distinct nonzero \(b\)-th powers have multiplicities divisible by \(p\): the first as many power-sum equations as distinct nonzero powers give an invertible Vandermonde with its columns rescaled by the nonzero values. Thus if there is any nonzero root, all \(p\) roots are nonzero and have the same \(b\)-th power for every \(b\). They lie in a single coset \(z\mu_g\). Frobenius stabilizes that coset and acts on cyclic labels by \(j\mapsto Qj+c\).

In the quotient \((\mathbb Z/g)/(Q-1)(\mathbb Z/g)\), every step adds the class of \(c\). Its order divides every orbit length in the coset, hence divides the total multiplicity \(p\). It also divides \(g\), which is prime to \(p\). Thus the class vanishes. The coset has a rational representative \(z_0\in\mathbb F_Q^\times\); rescale by it and use the untwisted Frobenius on \(\mu_g\). This does **not** require that the witness multiset contain a rational root. It rules out genuinely shifted affine clocks at this root budget.

## A trace witness exists at the first allowed degree

Necessity now follows: if \(L_h\mid r\) for every occurring orbit length \(h\), the \(r\)-th power of each rescaled root is 1, and the sum of the \(p\) ones vanishes. This also proves the claimed lower bound on factor degrees.

Let \(h\) be least with \(L_h\nmid r\). On the cyclic group \(\mu_{L_h}\subset\mathbb F_{Q^h}\), consider
\[
                      P_h(X)=\sum_{i=0}^{h-1}X^{rQ^i}-h .
\]
If \(h<p\), this is not the zero function: group exponents modulo \(L_h\). A nonconstant residue occurs and has coefficient between 1 and \(h<p\), and distinct residues give linearly independent functions because \(L_h\) is prime to \(p\). If \(h=p\), minimality gives \(L_1\mid r\). Now \(L_1\) and \(L_p/L_1\) are coprime: the extra factor comes from \(1+Q+\cdots+Q^{p-1}\), which shares with \(Q-1\) only possible divisors of \(p\), and \(p\nmid Q-1\). If the residue \(r\) were fixed under multiplication by \(Q\) modulo \(L_p\), then \(L_p/L_1\mid r\), hence \(L_p\mid r\), a contradiction. Its \(Q\)-orbit therefore has size \(p\), so each nonconstant residue in \(P_p\) has coefficient 1 and again the function is nonzero.

Choose \(\eta\) with \(P_h(\eta)\ne0\). Its actual degree is \(h\): otherwise it divides \(h\) properly, and minimality implies \(\eta^r=1\). Take its full Frobenius orbit and \(p-h\) copies of 1. The ghost is exactly \(P_h(\eta)\) in characteristic \(p\), and all missing powers vanish because every \(b\) is a multiple of \(g\) and there are \(p\) roots. If \(h>1\), a witness with fewer than \(h\) nonsplit roots could contain no orbit of length \(\ge h\), so cannot work. This proves the optimality claims.

For example over \(\mathbb F_3\), \(b=13,r=1\) first permits \(h=3\), and \(X^3+X^2-1\) is an explicit witness: it has no root in \(\mathbb F_3\), its root norm is 1 so its roots have order 13, and their trace is \(-1\). With \(b=5,r=1\) there is no three-root witness in \(\mathbb F_3\) because \(\operatorname{ord}_5(3)=4\). For \(p=2\), the criterion is exactly the two \(Q-1,Q+1\) clocks.

There is also a finite counting formula if needed. There are \((Q-1)/\gcd(g,Q-1)\) rationally based cosets. On one coset normalize by its rational representative, and for each orbit \(O\subset\mu_g\) write \(T_O=\sum_{\eta\in O}\eta^r\in\mathbb F_Q\). In the group ring of the additive group of \(\mathbb F_Q\), extract the coefficient of \(u^p\) with nonzero additive label from \(\prod_O(1-[T_O]u^{|O|})^{-1}\). Multiply by the coset count. This counts the rational polynomials with nonzero ghost, including multiplicities, without enumerating tuples.

Archive draws: [faithful chord necklaces](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57) suggests normalizing the action without claiming a fixed member of the selected tuple; [quadratic feeder twists](https://github.com/eliottcassidy2000/math/commit/af85a77dab66f3252f42291ca722d0fba4fd4b7f) suggests keeping the first field degree at which a branch exists; [the runner partition-function scout](https://github.com/eliottcassidy2000/math/commit/1436ab0306324e63186bff793fc5b92e4eb2d5c2) suggests extracting one coefficient only after recording the full contributing orbit statistic.
