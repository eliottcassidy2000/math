# Scaling an unramified chart bank turns Frobenius into a constant projection

December 10, 2026. [The signed dyadic Pell calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796887457788229) includes coincident residues, so a constant-residue lift could still choose different target roots. In a bank with étale reduction, there is an exact general rule: **after any positive scaling, every Frobenius lift is a constant projection**. Its existence is decided by the total degree and the presence of a visible residue-field point.

Let \(p\) be prime, \(a\ge1\), and let \(F(T)\in\mathbb Z_p[T]\) be monic of degree \(D\ge1\) with squarefree reduction \(\overline F\in\mathbb F_p[T]\). In the unscaled finite étale algebra write \(T=K\), and set \(x=p^a K\) and \(R=\mathbb Z_p[x]\). Then the exact criterion is
\[
\boxed{\ R\text{ has a Frobenius lift}\quad\Longleftrightarrow\quad
D\le p\quad\text{and}\quad \overline F\text{ has a root in }\mathbb F_p.\ }
\]
The lifts are in bijection with these roots. The lift belonging to \(c\) sends \(x\) to the scalar \(p^a\widetilde c\), where \(\widetilde c\in\mathbb Z_p\) is the unique \(F\)-root lifting \(c\).

## Proof

The monic polynomial of \(x\) is \(G(X)=p^{aD}F(X/p^a)\), and \(R/pR=\mathbb F_p[X]/(X^D)\). Write a lift as \(x\mapsto h(x)\) with its unique degree-\(<D\) representative. Its reduction must be \(X^p\bmod X^D\). In particular the linear coefficient of \(h\) is divisible by \(p\) whenever present.

Over a splitting field, evaluate \(h\) at every \(p^a\beta\) for an \(F\)-root \(\beta\). Each result is \(p^a\) times some \(F\)-root, since \(G(h(x))=0\). All \(\beta\)'s are integral, and the higher terms have a factor \(p^{2a}\), so the constant coefficient \(h_0\) is divisible by \(p^a\). Thus
\[
h(p^a\beta)/p^a\ \equiv\ h_0/p^a\pmod p
\]
at every root in the residual algebraic closure: the linear term divided by \(p^a\) is still divisible by \(p\), and so is every higher term. All possible targets therefore reduce to the same \(c\in\mathbb F_p\). Because the residual polynomial is squarefree, exactly one \(F\)-root can reduce to \(c\); it is in \(\mathbb Z_p\) by Hensel lifting. Hence \(h(x)\) is that same scalar \(p^a\widetilde c\) on every chart and therefore in \(R\). Its reduction is zero, so \(X^p\) must be zero in \(\mathbb F_p[X]/(X^D)\), i.e. \(D\le p\).

Conversely, for each \(c\in\mathbb F_p\) with \(\overline F(c)=0\), evaluation \(x\mapsto p^a\widetilde c\) followed by scalar inclusion preserves the polynomial relation. If \(D\le p\), its reduction agrees with Frobenius on the generator and hence on all of \(R/pR\). This proves both the criterion and the classification.

## Real cyclotomic charts, without ramified orders

Take \(F=\prod_{n\in I}\Psi_n\) for distinct orders \(n\ge3\), all prime to \(p\). The roots of every reduction are indexed by primitive roots of order \(n\) up to inversion; the trace \(z+z^{-1}\) determines this inverse pair. Thus no reduction has repeated roots and different orders do not collide. The residue chart has a root in \(\mathbb F_p\) exactly when some \(n\mid p-1\) or \(n\mid p+1\): Frobenius must send \(z\) to \(z\) or \(z^{-1}\). Each such \(n\) provides all \(\varphi(n)/2\) of its roots as possible constant projections. Therefore the criterion is explicit from the index set and works without resolving any compatibility at higher powers of \(p\).

At \(p=5\), the available anchor orders are \(3,4,6\). An isolated order \(7\) has degree \(3\le5\) but no lift after scaling; adding order \(3\) gives degree four and a constant lift; adding order \(8\) to that board raises the degree to six and destroys it. Before scaling, all of these prime-to-five banks have ordinary, noncollapsed étale Frobenius transport. Scaling has not removed their chart fields; it has removed the ability of the one integral coordinate to distinguish their Frobenius outputs.

This result is about the scaled finite gluing model. The ramified predecessor rule and the signed dyadic coincidences are different cases, not consequences of the squarefree hypothesis used here.
