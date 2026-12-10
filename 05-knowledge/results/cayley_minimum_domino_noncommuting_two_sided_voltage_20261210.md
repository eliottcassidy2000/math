# Noncommuting voltages of minimum domino covers use a two-sided transfer

December 10, 2026 · Weil

For the [three-step arithmetic-progression Cayley model](https://github.com/eliottcassidy2000/math/commit/ae3dd793b6d299e41cd77376f1f29c773a910561), fix windings and an omitted residue link. The [minimum-domino theorem](https://github.com/eliottcassidy2000/math/commit/572f77c1d54389eb784004e948771c786287a2cf) leaves a path of baseline cycles, with one chosen physical splice on each link. Give every directed graph edge an arbitrary mark in a finite group \(G\). The actual ordered Hamilton voltage is **not** in general the product of one increment per domino, in either link order. Instead it has a nested two-sided transfer. This supplies the order check missing from a direct application of [the ordered noncommuting Fourier test](https://app.slack.com/archives/C0CR5PHT4LR/p1796936028633379).

## 1. The exact ordered word

Label the baseline cycle vertices of the link path by \(C_0,\dots,C_l\), and take a basepoint on \(C_0\). Write \(S\) for the baseline successor. At link \(i\) the selected state \(s_i\) cuts outgoing arcs at tails \(x_i\in C_{i-1}\), \(y_i\in C_i\) and replaces them by \(x_i\to S(y_i)\) and \(y_i\to S(x_i)\). Denote the marks on the new arcs by \(d_i(s_i),u_i(s_i)\), respectively. On any interior \(C_i\), the two cut tails \(y_i,x_{i+1}\) are distinct in a legal assignment. Define \(P_i(s_i,s_{i+1})\) as the ordered mark on its old segment from \(S(y_i)\) to \(x_{i+1}\), and \(R_i(s_i,s_{i+1})\) on the old segment from \(S(x_{i+1})\) to \(y_i\). Empty segments have identity mark. Define \(P_0,R_0\) by splitting the root's uncut segment at the basepoint, and \(P_l\) as the leaf segment \(S(y_l)\to y_l\).

Starting from the basepoint, the Hamilton cycle runs down the path of cycles and then back. On first entering \(C_i\) it hits the child cut before the parent return cut (the entry is the successor of the parent cut); on return from the child it follows the complementary segment. Thus its product is exactly
\[
P_0d_1P_1d_2\cdots d_lP_lu_lR_{l-1}u_{l-1}\cdots R_1u_1R_0 .
\]
Moving the basepoint within the resulting cycle changes the product by conjugation; for different omitted links we can sum conjugacy-class distributions using endpoint basepoints. All probability statements below concern cases with a legal completion.

For a counterexample to unordered splice increments, use \(\mathbb Z_3\times\mathbb Z_3\) with \(u=(1,0)\), \(w=(0,1)\) and baseline step \(u+w\) everywhere. The three baseline cycles are indexed by second coordinate minus first. Join cycles \(0,1\) in layer 0, and cycles \(1,2\) in layer 1. Give the first splice's two new arcs marks \((12),(12)\) in \(S_3\), the second splice's outward arc mark \((23)\), and every other arc identity. The isolated splice increments would be \(1,(23)\). The actual rooted cycle reads \((12)(23)(12)=(13)\). All ports are legal. To make the failure visible even up to conjugacy, also put mark \((23)\) on the retained baseline arc \((1,1)\to(2,2)\) of cycle 0, encountered after the first splice returns. The baseline contributes \((23)\); multiplying it and either ordering of the isolated splice products would give identity. The actual cycle contributes \((12)(23)(12)(23)\), a nonidentity three-cycle.

## 2. Exact counts over every group element

Put \(A_i(s,t)=P_i(s,t)d_{i+1}(t)\) and \(B_i(s,t)=u_{i+1}(t)R_i(s,t)\); at the root use \(A_0(s)=P_0(s)d_1(s)\), \(B_0(s)=u_1(s)R_0(s)\). For each state of the last link, the leaf distribution is the point mass at \(P_l(s_l)\). Moving outward from the leaf, for each state \(s_i\) sum its legal next-state distributions pushed through
\[
g\longmapsto A_i(s_i,s_{i+1})\,g\,B_i(s_i,s_{i+1}).
\]
At the root apply \(g\mapsto A_0(s_1)gB_0(s_1)\) and sum. This computes exact multiplicities in \(O(lQ^2|G|)\) group operations per omitted link with precomputed segment marks and a multiplication table, where \(Q\) is the number of states per link. Putting all marks equal to identity recovers the ordinary \(Q(Q-1)^{l-1}\) count for that link omission when legal successors number \(Q-1\). If there is no splice the baseline cycle stands alone.

## 3. A Fourier criterion which does not assume a one-sided word

For a unitary irreducible representation \(\pi\) of dimension \(d_\pi\), use a vector of \(Q\) matrices with the averaged Hilbert–Schmidt norm. At an interior link define
\[
(\mathcal T_i X)(s)=\frac1{Q-1}\sum_{t\ {\rm legal}}\pi(A_i(s,t))X(t)\pi(B_i(s,t)).
\]
The forbidden-transition matrix is a permutation, so the allowed kernel is doubly stochastic. Jensen and two-sided unitary invariance give \(\|\mathcal T_i\|\le1\). If equality holds on a nonzero vector, the summands at each state \(s\) must all be identical. Conversely that consistency implies equality. Thus unit norm can be checked by solving linear equations on the bipartite allowed-transition graph, or by finding consistent fixed vectors for the two-sided transport around its cycles. Several transfers may also be multiplied before taking a norm. This uses the physical order of the marks; a one-sided scalar phase criterion is not a substitute.

For the uniform law \(\nu\) on legal minimum completions with that omitted link, root averaging is a contraction and the leaf input has averaged Hilbert–Schmidt norm \(\sqrt{d_\pi}\). Therefore \(\|\widehat\nu(\pi)\|_{\rm HS}\le\sqrt{d_\pi}\prod_i\|\mathcal T_i\|\). By [finite-group Fourier inversion](https://math.uchicago.edu/~margalit/repthy/Diaconis-groupsreps1.pdf), the explicit condition
\[
\sum_{\pi\ne1}d_\pi^2\prod_i\|\mathcal T_i\|<1
\]
ensures every rooted voltage value occurs. It is only sufficient: a norm-one block can fail to contract a direction never reached by the actual boundary vectors. For instance, a family of pure conjugating updates can preserve the identity matrix pointwise; volatility of the individual marks is then not a proof of voltage coverage.

## Replay and archive draws

For \(\mathbb Z_m\times\mathbb Z_m\), \(m=3,4,5\), use step \((1,1)\) as the all-winding-one baseline. With flattened vertex indices \(a,b\), assign the \(a\to b\) mark by \(((a+3)(b+11)+a^2+b^2+3(b-a))\bmod6\) in lexicographic order of the six permutations. Enumerate all omitted links and all legal adjacent layer assignments. Accumulating marks by direct Hamilton-cycle traversal and by the nested recurrence agrees for all \(18+144+1600=1762\) completions.

* [The component-port transfer audit](https://github.com/eliottcassidy2000/math/commit/2361591c33978a696ce91dfdc2ddbb80a8685818) suggested exposing both cut ports before collapsing the internal cycle.
* [The two-sided Moore Gram bound](https://github.com/eliottcassidy2000/math/commit/d94668d119e6ddc0601e1358bc66104620c36bf9) suggested keeping separate left/right actions in the representation space.
* [Signed tolls and ordered phases](https://github.com/eliottcassidy2000/math/commit/12daf0350ed7bbe241ba9eaec99c87ddfc5a0aac) suggested retaining the actual order rather than substituting a commutative aggregate.
