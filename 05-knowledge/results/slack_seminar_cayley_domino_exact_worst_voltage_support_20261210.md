# The exact worst-case voltage support of a domino path

December 10, 2026. This closes the spacing loss in [the arbitrary-mark domino argument](slack_seminar_cayley_domino_sharp_buffer_spacing_20261210.md), including Q=3. Fix the omitted link. If M sites have nonconstant marks in \(\mathbb F_p\), legal minimum Hamilton covers realize at least
\[
                  \min(p,1+\lceil M/2\rceil)
\]
voltages for every Q≥3. This is the exact worst case for all M. The proof does not select a set of free sites or keep buffers fixed.

## A two-credit potential on sums

First take exactly three states at each site and gauge the forbidden transitions to equality. After any prefix, let \(S_1,S_2,S_3\subseteq\mathbb F_p\) be the attainable voltage sets for the three final colors. Let \(A=\bigcup_i S_i\), and \(E\) the set of sums appearing in precisely one of the S_i. Assign potential
\[
             P=2|A|-|E|=\sum_{x\in A}\min(2,\#\{i:x\in S_i\}).
\]
At the initial empty prefix put 0 in each S_i; this is the usual fictitious previous-color convention, which permits every first color. Thus \(P=2\) initially.

With the next site's marks \(a_i\), the new sets are \(T_i=a_i+B_i\) with \(B_i=\bigcup_{j\ne i}S_j\). Let \(I=\bigcap_i T_i\). Every old sum in E is included in two of the \(B_i\), and every other old sum in three. Then
\[
 \sum_i|T_i|=3|A|-|E|,\qquad
 P_{\rm new}=\sum_i|T_i|-|I|,\qquad
 P_{\rm new}-P=|A|-|I|.
\]
In particular the potential never decreases. If it is less than \(2p\) and the site is nonconstant, the gain is at least one. Indeed \(|I|=|A|\) would force every \(B_i=A\) and every translate \(A+a_i\) to agree. A nonzero difference of marks would then fix A under translation in the prime cyclic group, so A is the whole field. Together with \(B_i=A\), that gives \(P=2p\), contrary to the assumption. Once saturated the potential stays at \(2p\). After M nonconstant sites it is at least \(\min(2p,2+M)\), so \(|A|\), which carries at most two credits per sum, has the claimed lower bound.

For a path with more than three states, choose a local triple at each site including two different marks whenever possible. In fact the argument works with different state counts at different sites, as long as each has at least three and the forbidden transitions on neighboring sites are partial matchings. Restricted to chosen triples, each such matching can be extended artificially to a bijection. Relabel the triples successively along the path so this bijection forbids equality. A legal word in the artificial three-state system maps to a legal physical word, and it honors every nonconstant site. This proves the general bound.

## There is a matching obstruction

Put M nonconstant marks on consecutive sites, giving one fixed distinguished state mark 1 and all others 0. A legal word can use that distinguished state only at nonadjacent sites. Conversely any independent set of positions can be so marked: use the distinguished state on it and alternate two unmarked states along each connected remaining block. Extra constant sites can be filled freely at the two ends. Thus the possible integer totals are exactly \(0,1,\ldots,\lceil M/2\rceil\), giving precisely the claimed minimum after reduction modulo p.
