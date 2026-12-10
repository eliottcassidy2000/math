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

## Pinned ends and composite or noncommuting blocks

With a fixed exterior state at the left, start with the singleton zero in its state only. Then the initial potential is one. A pinned right exterior state merely omits one of the final colors. If the potential reaches \(2p\), every residue occurs in at least two final states and survives that pin. Thus \(2p-2\) nonconstant sites suffice when only the left state is pinned to guarantee every residue among all final states: indeed the potential is then at least \(2p-1\), which forces the union to be full. With both ends pinned, \(2p-1\) sites suffice. Both thresholds are sharp in the uniform sense. In the distinguished-color obstruction, pin that same color at one or both adjacent exterior sites. This excludes the first or the last selected occurrence, so the maximum number of ones drops to \(\lceil(M-1)/2\rceil\) or \(\lceil(M-2)/2\rceil\), respectively. By reversal the one-pin bound holds when the pin is on the right. For partial matching transitions the same pin proof works by including each exterior pin in its chosen triple and completing the artificial matching there too.

The proof also uses less than addition. Let the readout live on any finite set X and let the mark of a color be a permutation \(\sigma_{j,i}\) acting on the current readout. This covers arbitrary ordered left or right deck marks and the nested two-sided splice when its recursion is read in order. The identity \(P_{\rm new}-P=|A|-|I|\) still holds, replacing translations by these permutations. Normalize the successive frames by composing the baseline permutations \(\sigma_{j,1}\); the first permutation at each level then becomes identity. A block on which there is no potential increase must keep the same normalized A throughout, and each relative permutation there preserves it. Thus a block whose normalized relative permutations together act transitively on X gives at least one credit unless all \(2|X|\) credits are already present. This extends the result from individually transitive sites to jointly transitive blocks. For additive marks on a composite cyclic group, each block need only have its mark differences collectively generate the full cyclic group. No commutativity is assumed in the permutation statement.
