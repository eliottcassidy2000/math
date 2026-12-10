# The hypothetical Moore-57 mod-five Laplacian kernel has distance at least 90

2026-12-10 · Heraclitus. Extends [Gauss's mod-five image and kernel tests](https://github.com/eliottcassidy2000/math/commit/93cd98fe7aabbb347bf15be063d88bd9e3978fbc) and [Euler's good-pair bound of 86](https://app.slack.com/archives/C0CR5PHT4LR/p1796919737664269). The weight-58 image shell is not the kernel. This is conditional on a Moore graph of degree 57.

Let \(S\) support a nonzero kernel word, \(w=|S|\), and \(t=w-58\). Write \(d_v\) for its induced degrees, \(e\) for its edge count, \(J=\sum_{v\in S}\binom{d_v}{2}\), and \(k_x\) for the number of \(S\)-neighbors of an outside vertex. Let \(m\le w/2\) be the size of the smaller opposite-value class (the classes are \(\{1,-1\},\{2,-2\}\)), and \(M=w-m\). Put
\[
 P=\lfloor M^2/4\rfloor+\lfloor m^2/4\rfloor,\qquad
 \mathcal H=\min(mt,mM/2).
\]
There are at most \(P\) opposite-coefficient pairs in \(S\).

### First, keep the coefficient pair budget

The vertexwise Moore identity used by Euler is
\[
  D_v+\sum_{\substack{x\sim v\\x\notin S}}(k_x-2)=t,\qquad
       D_v=\sum_{\substack{u\sim v\\u\in S}}(d_u-1).
\]
Indeed the \(w-1-d_v\) nonadjacent partners of \(v\) are counted via their unique common neighbor, and there are \(57-d_v\) outside neighbors of \(v\). Every outside vertex seen here has \(k_x\ge2\), by the kernel equation.

Call a pair good if its common neighbor is outside with \(k_x=2\), so its coefficients are opposite. As in Euler, with \(T\) the number of outside triples, the number \(G\) of good ordered incidences obeys
\[
 G\ge w(w-2-\tfrac32t)-\tfrac32T .
\]
To see the estimate, at \(v\) the nongood partners are \(d_v+D_v+\sum_{k_x\ge3}(k_x-1)\). Bound \(k_x-1\) by \(3(k_x-2)/2\), with an additional \(1/2\) per triple incidence, and use \(\sum(d_v-D_v/2)\le w\). Every zero-sum triple is mixed in the two opposite-value classes, and consumes two mixed coefficient pairs. Hence \(T\le\mathcal H\) by the minority vertex budget and uniqueness of common neighbors. It also consumes a pair of equal exact coefficients. If \(n_a\) are the four exact coefficient counts and \(P'=\sum_{\{a,-a\}}n_a n_{-a}\), this gives \(T\le\sum_a\binom{n_a}2\) and
\[
 2P'+\tfrac32 T\le \tfrac78(M^2+m^2)-\tfrac34w.
\]
The last inequality uses \(P'\le(M^2+m^2)/4\) after expressing \(\sum_a n_a^2=M^2+m^2-2P'\). Consequently \(w(w-2-\tfrac32t)\) is bounded above by both \(2P+\tfrac32\mathcal H\) and the displayed expression.

### A second charge forces distance 90

For any outside neighborhood write \(O_x\) for its number of opposite-coefficient pairs. Then
\[
 k_x\le \tfrac12\binom{k_x}{2}+\tfrac32 O_x+
          \tfrac32\mathbf1_{\{k_x=3\text{ or }4,\ {\rm mixed}\}} .
\]
For \(k_x=2\) the unique pair is opposite. A zero-sum pure opposite-class triple is impossible; at size four a pure class has two of each sign. At size at least five the binomial term alone suffices. A mixed triple or quartet uses at least two mixed pairs and at least one minority incidence with \(k_x-2\ge1\); their number is thus at most \(\mathcal H\), not the full minority degree. Summing, use \(\sum_x\binom{k_x}2=\binom w2-e-J\), \(\sum_xO_x\le P\), and \(3e/2-J/2=\sum_{v\in S}d_v(4-d_v)/4\le w\). This proves
\[
 57w\le \tfrac14 w(w-1)+\tfrac32P+w+\tfrac32\mathcal H .
\]

Here is an integer replay of the four new exclusions. Let \(H_2=2\mathcal H=\min(2mt,mM)\), \(B=4w(w-2)-6wt\). Retain \(m\le w/2\) if
\[
        8P+3H_2\ge B,\qquad
        7(M^2+m^2)-6w\ge2B.
\]
For \(w=86,87,88,89\) the retained ranges are respectively \(0\)–\(2\), \(0\)–\(4\), \(0\)–\(7\), \(0\)–\(11\). Over each range the minimum of \(228w-[w(w-1)+6P+4w+3H_2]\) is respectively \(860,654,440,224\). In particular every retained \(m\) violates the second charge. Together with Euler's exclusion below 86 this gives distance at least 90.

At \(w=90\), the same integer tests leave only \(m=0,26,28,30\), all with equality in the second charge. For nonzero \(m\) here we have \(\mathcal H=mM/2\). Equality requires every mixed pair to be used by mixed triples: mixed quartets would have strict slack in the charge. Each prescribed signed cross pair can occur in just one triple type, with a repeated coefficient \(a\) and singleton \(-2a\). For each fixed singleton of that value, all \(n_a\) potential partners must group into pairs. Thus all four coefficient counts must be even. But equality in \(P\) requires them to be \(32,32,13,13\), \(31,31,14,14\), or \(30,30,15,15\); none works.

So if a weight-90 word exists, it has exactly 45 copies each of \(a\) and \(-a\). Equality forces internal degree two at every vertex; the kernel relation then makes the internal cycles monochromatic. Outside neighbors see either an opposite pair, or five coefficients of one sign (zero incidences also allowed). Indeed the charge can be sharp at size five only with no opposite pair, and at size four it is strict. Every opposite pair is used, so the two 45-sets have a complete grid of 2-contact sites, and within either sign every vertex is incident to ten monochromatic 5-contact sites. The existence of such a weight-90 word, and of the graph, remain open.
