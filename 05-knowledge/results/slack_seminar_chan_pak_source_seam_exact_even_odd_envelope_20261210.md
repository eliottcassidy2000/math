# The monotone source seam has a sharp even–odd absolute count envelope

December 10, 2026. Complements [Hadamard's transitive-spine seam, which chooses the gain](chan_pak_domino_flip_sharp_budget_20261210/README.md). This computes the absolute Hamilton count range endpoints in that particular binary construction. It is not Chan–Pak cofiniteness.

Use a transitive m-vertex spine \(x_1\to\cdots\to x_m\). Before the flip \(u\) is a global source, \(u\to v\), and \(x_1\to v\). Put \(b_i=1\) when \(v\to x_i\), so \(b_1=0\). Let k count the ones. In the nontrivial range \(1\le k\le m-2\), the **minimum and maximum after flipping the source arc** at fixed k are, respectively,
\[
 1+2^{m-k},\qquad
 3\cdot 2^{m-1}-3\cdot2^k-2^{m-k-1}+5.
\]
The minimum uses all ones at the right end. The maximum uniquely uses the k ones in positions 2 through k+1, immediately after the fixed zero. The extrema are not an assertion that every intervening odd count occurs.

Let B=\(\sum_i b_i2^{i-1}\). The flip gain is \(2^m-B\) by the preceding seam argument. Since \(u\) is a source, before the flip its path count is that of \(v\) and the spine. A path there chooses the subset preceding v; both parts are increasing. Let j be the first omitted spine index and i the last chosen index. When \(i<j\) the subset is an initial segment and the contact test is exactly a rise 0→1, including virtual endpoints \(b_0=0,b_{m+1}=1\). When \(j<i\), the chosen and omitted pair forces \(b_j=1,b_i=0\); the \(i-j-1\) intermediate positions can go on either side. Hence
\[
 h_{\rm before}
 =\#\{i: b_i=0,\ b_{i+1}=1,\ 0\le i\le m\}
   +\sum_{\substack{j<i\\b_j=1,\ b_i=0}}2^{i-j-1}.
\]

Now change an adjacent 01 to 10 away from the fixed first bit. The weighted inversion sum increases by at least one: gain the inverted pair itself, and every inversion to its left or right can only increase in weight. The neighboring rise contribution changes by \(b_{i+2}-b_{i-1}\ge-1\), using the virtual endpoints. Thus the old count never decreases while the gain strictly increases, since B decreases by \(2^{i-1}\). Consequently moving all ones right or left identifies the unique two endpoint words at fixed k. At the right endpoint word the starting count is one. At the left endpoint word there are two rises and the weighted inversion sum factors as
\[
 \left(\tfrac12-2^{-(k+1)}\right)\bigl(2^m-2^{k+1}\bigr)
 = 2^{m-1}-2^k-2^{m-k-1}+1.
\]
Substitution gives the two endpoints. The all-zero and all-ones-after-the-first words separately give \(2^m+1\) and 3.

Finally maximize over k. For m≥4 the interior optimum is \(k=\lfloor(m-2)/2\rfloor\), since the penalty difference between k+1 and k is \(3\cdot2^k-2^{m-k-2}\). It also beats both boundary words. Thus the exact largest count within the construction is
\[
 \begin{cases}
 3\cdot2^{m-1}-5\cdot2^{m/2-1}+5,&m\text{ even},\\
 3\cdot2^{m-1}-7\cdot2^{(m-3)/2}+5,&m\text{ odd},\ m\ge5.
 \end{cases}
\]
The small m=1,2,3 values are 3,5,9. Appending a final 1 adds a transitive sink after the flip, so the reachable sets are nested in m. Any word with a terminal 0 has gain at least \(2^{m-1}+2\), so testing a fixed target in this family requires looking only through logarithmically many effective spine sizes. This distinguishes choosing the even gain from choosing an absolute odd target.
