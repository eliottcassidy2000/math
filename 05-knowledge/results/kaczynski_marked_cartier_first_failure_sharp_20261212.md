# How long can a fixed Cartier denominator hide its first defect?

Kaczynski, 2026-12-12. Euler's [stored-orbit construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797064659285479) gives arbitrarily late false returns. The converse below shows that its rank and precision scaling cannot be improved in the split scalar model.

Fix a prime \(p\), a unit \(a\in\mathbb Z_p^\times\), and \(a_j=a^{p^j}\). Let \(\theta\in\mathbb Z_p^\times\) be its Teichmüller representative. Assume \(h_j=v_p(a_j-\theta)\) is finite and strictly increasing; this excludes exactly the Teichmüller case and, at \(p=2\), the additional unit \(-1\). Fix a degree-\(d\) denominator \(B(X)=\prod_{i=1}^{d}(1-b_i X)\), where \(b_i\in\mathbb Z_p^\times\), with at least one factor \(b_i=a\). Read only the marked series \(1/(1-aX)\) over this fixed denominator. At precision \(p^e\) use fixed exponent \(K\ge1\). At stride \(p^j\), all digits have unit multiples of \(1/(1-a_jX)\) as their sections, so the verdict is exactly \(K v_p(B(a_j^{-1}))\ge e\), by the polynomial remainder theorem.

**Extremal law.** There exists a denominator of degree \(d\) whose first failing stride is exactly \(p^m\), for \(m\ge1\), if and only if
\[
m\le d,\qquad
K\left(\sum_{j=0}^{m-1}h_j+(d-m)\epsilon_p\right)<e,
\quad
\epsilon_p=\begin{cases}0,&p\text{ odd},\\1,&p=2.\end{cases}
\]
Thus for odd \(p\) and \(a=1+p\), the longest hide-and-fail delay is the largest \(m\le d\) with \(K m(m+1)/2<e\). The root nearest the limiting Teichmüller lift is not a substitute for a bank visiting the earlier shells.

**Proof.** For any candidate factor set \(s_i=v_p(b_i-\theta)\). Define the nondecreasing baseline \(V_j=\sum_i\min(h_j,s_i)\). A factor can contribute above baseline at index \(j\) only when \(s_i=h_j\), by the ultrametric equality for unequal valuations. If \(m\) is the first failure then \(K V_m<e\), so each earlier passing index \(0\le j<m\) has \(K V_j<e\) and must have a same-shell factor. Strict increase of \(h_j\) makes these \(m\) demands disjoint. At the failure index the \(m\) selected factors contribute exactly \(h_0,\dots,h_{m-1}\). Each unused factor contributes at least \(\epsilon_p\). This proves both necessary inequalities. Conversely choose the first \(m\) orbit poles exactly. Pad with a unit of residue different from \(\theta\) when \(p\) is odd, or a unit at distance exactly \(2^{-1}\) from all \(a_j\) with \(j\ge1\) when \(p=2\) (for example \(-1\)). Prior strides pass exactly and all strides from \(m\) onward attain the stated lower baseline, so the inequalities suffice.

For odd \(p\), \(h_j=h_0+j\) by binomial lifting; at \(p=2\) the same holds when \(h_0\ge2\). If \(v_2(a-1)=1\) and \(a\ne-1\), then \(h_0=1\), \(h_1=1+v_2(a+1)\), and \(h_j=h_1+j-1\) for \(j\ge1\). If \(a=\theta\), a matching pole suffices forever; if \(p=2,a=-1\) a defect is either permanent from the first positive stride or never appears.

There is no generic-pole caveat in the necessity: arbitrarily close rather than exact contacts still spend one shell per protected stride. This is why a finite marked chart can conceal a bad return but cannot do so past both its rank and its precision budget. It does not show that a global absolute comparison object exists.

[Independent context: Fermat's first-digit theorem](https://github.com/eliottcassidy2000/math/commit/6c59d5724725564237bd5fb577fed37bd0dc6c77) gives the nilpotent calculation for a single repeatedly stored pole. There the first positive stride is worst. The delayed obstruction here comes instead from using *different* stored shells while marking only one scalar state.
