# Forced seams and the two 23-path composition registers

## What really transfers from removing \(\{1,3\}\)

At 15, the square-sum graph is unicyclic and the only degree-three vertices are 1 and 3. A Hamiltonian path must omit one edge of the cycle. The omitted edge has to lower both overloaded degrees, hence is literally \(\{1,3\}\). This is a local compatibility certificate, not numerically the same problem as nonexistence of a tournament with 7 or 21 paths. The tournament counterpart is to model *cycle supports and their forbidden co-occurrences*, rather than to delete an arc bearing a numerical label.

In the [Rédei–Berge expansion](https://arxiv.org/abs/2307.05569), let \(\Omega(T)\) be the graph whose vertices are directed odd cycles (length at least three), joined when their supports meet. Then \(H(T)=I(\Omega(T),2)\), the independence polynomial at 2. Each nontrivial strongly connected component of a tournament contains an odd cycle on all or all but one of its vertices, by [Moon's pancyclicity theorem](https://doi.org/10.4153/CMB-1966-038-7). Such a cycle meets every other odd cycle in that component. No directed cycle spans more than one strong component. Hence **every connected component of \(\Omega(T)\) has a universal vertex**. At that chosen cycle, deletion/contraction has the exact form \(I(\Omega_i,z)=I(\Omega_i-v,z)+z\): the long cycle can be admitted only alone in its strong component. This is a forced seam constraint, not an arbitrary removal.

There are two particularly sharp links to the Chan–Pak gaps.
- \(I(\Omega,2)=7\) would force precisely three pairwise conflicting cycles: \(\Omega=K_3\). Indeed \((7-1)/2=3\), and the only alternative would ask for an independent pair on one cycle vertex. All these cycles would lie in one strong component. [Busch's bound](https://doi.org/10.37236/1141) confines an H=7 strong component to order at most four, and the count sets there omit 7.
- Zeckendorf's legal nonadjacency words are independent sets of a path \(P_s\). With one color per selected slot their counts are Fibonacci; with two colors they satisfy \(L_s=L_{s-1}+2L_{s-2}\) and \(L_0=1,L_1=3\), giving \(1,3,5,11,21,\dots\). In particular \(I(P_4,2)=21\). But \(P_4\) has no universal vertex: **the literal weighted Zeckendorf board producing 21 is not a possible tournament conflict graph.** More generally no \(P_s\) with \(s\ge4\) is possible as a component. This is a direct structural explanation for why that particular route to 21 fails. The full exclusion of 21 also uses order bounds and a small census: by ordered-join multiplicativity and the absence of 7 a strong component would have to realize 21 itself, hence its order would be at most six by Busch. The ordinary [repo gap proof](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md#8-permanent-gaps-h--7-and-h--21-are-impossible) and independent permutation replay exclude it. The path observation alone would not rule out other hypothetical conflict graphs of the same numeric weight.

Thus the actual structural transfer is to impose overlap legality *before* evaluating the count. A Ferrers/Zeckendorf row is still useful as a target address: a lexicographic nonadjacency chart splits into one unselected interval and two selected-color intervals, of sizes \(L_{s-1},L_{s-2},L_{s-2}\). But treating those intervals as if every corresponding tournament cycle could be glued in with only adjacent conflicts discards the required long cycle.

## A polynomial that compiles real compositions

For integer \(q\ge1\), define \(F_T(q)=\sum_{f:V(T)\to [q]}\prod_j H(T[f^{-1}(j)])\), with empty sets contributing 1. Equivalently, from the cycle expansion,
\[
F_T(q)=\sum_{\mathcal F}2^{|\mathcal F|}q^{|V|-|\bigcup\mathcal F|+|\mathcal F|},
\]
where \(\mathcal F\) is a vertex-disjoint set of directed odd cycles. Each selected cycle is monochromatic and contributes one color choice. This supplies a nonnegative-coefficient polynomial; \(F_T(1)=H(T)\). \(F_T(2)=B(T)=p_2(T)+2H(T)\), where \(p_2\) counts ordered covers by two nonempty directed paths.

**Ordered join:** \(F_{T\to U}=F_TF_U\). In particular adding a transitive tail of \(m\) vertices multiplies by \(q^m\) without changing the height at 1.

**Cyclic substitution:** let \(\mathsf C(T)=C_3[T,\bullet,\bullet]\), with the two new vertices singletons. Then exactly
\[
F_{\mathsf C(T)}(q)=q\bigl(F_T(q+1)+qF_T(q)-F_T(q-1)\bigr).
\]
Proof: for the two ports of different colors, there are \(q(q-1)\) choices and the path count for each colored class uses only an ordered join. For the same port color, there are \(q\) choices. On that color's subset \(S\subseteq V(T)\) the contribution is \(3H(T[S])+p_2(T[S])\), except at \(S=\varnothing\) where it must be reduced by 2 (the two singletons form one arc). The sum of \(p_2(T[S])\) times the other factors is \(F_T(q+1)-2F_T(q)+F_T(q-1)\), from splitting the distinguished color into two ordered nonempty subcolors by inclusion-exclusion. Combining proves the formula, including the case \(T=\varnothing\) with \(F_\varnothing=1\).

**Overlap gluing:** on a shared subboard one must keep the support variables of the cycle packing polynomial or the endpoint-conditioned path covers. The univariate \(F_T\) does not know which two runs hit the same vertex or how ports are aligned. The [two-port gluing note](TWELVE-REPAIRS-FIFTEEN-DUADS-AND-TWO-PORT-SEAMS.md) supplies an exact relative phase test. A local switch is best used to calibrate or change this state, not to carry an entire large construction one vertex at a time.

As an operator on polynomials \(\mathsf C(q^r)=q^{r+2}+2\sum_{j\ {\rm odd}}\binom rj q^{r-j+1}\), so shared cyclic substitution is coefficientwise positive. At \(q=1\) its value on \(q^r\) is \(1+2^r\) for \(r\ge1\). The appearance of subtraction in the transfer does not mean it can cancel a positive protected difference.

## Exact consequences for the 23 to 25 starting pair

Use colex backward-arc bits \(01,02,12,03,\dots\). The order-six one-flip pairs of masks \((1088,9280)\) and \((1041,1105)\) each have heights \(23,25\); the flips are bits 13 and 6 respectively. The two possible starting polynomials and the common target polynomial are
\[
\begin{array}{c|l}
T_{23,a}&q^6+10q^4+12q^2\\
T_{23,b}&q^6+12q^4+10q^2\\
T_{25}&q^6+12q^4+12q^2.
\end{array}
\]
Verification by permuting labels (or cycle collections) for all \(2^{15}\) masks: there are 1440 labeled arcs of each difference type \(2q^2\) and \(2q^4\) directed from height 23 to 25. To compute \(B\) without cycles, for each complete vertex order count backwards adjacent steps. Zero backwards contributes one path and five possible two-path covers; one backwards contributes one forced two-path cover; more contributes none. This gives \(B\) values \(272,296,304\). For six vertices the polynomial is supported on degrees \(6,4,2\) with leading coefficient 1, so \(H,B\) determine it.

Therefore joining the same \(m\)-site transitive tail and applying the cyclic wrapper produces literal single-flip pairs
\[
23+272\cdot2^m\ \longrightarrow\ 25+304\cdot2^m,\qquad
23+296\cdot2^m\ \longrightarrow\ 25+304\cdot2^m.
\]
These count and construct infinite families without a search over successive arc flips. But the exact +2 gap cannot survive *any* common suffix of joins and cyclic wrappers once it uses a cyclic wrapper. The input differences are \(2q^4\) and \(2q^2\), which stay nonnegative under these operations. Joins with a common nonempty tournament cannot shrink their value at 1. A cyclic wrap strictly increases it because the difference stays supported in positive degrees. This sharpens the problem: an independent overlap or different continuations, not another shared tail, is necessary to recover +2.

Even using different transitive tail lengths and allowing any 23 or 25 cores cannot preserve +2 through this one wrapper. The possible normalized \(B(T)/2^{|V|}\) values at 23 are \(17/4,37/8\), and at 25 are \(4,19/4,137/32\). For completeness, the full strong-core replay is: size six minimum masks for 23 are \(1041,1088,1096,1155\); for 25 they are \(1105,1162\). At order seven the sole strong 25 core has minimum mask 32778 and \(B=548\). Enumerate minimum masks over all vertex permutations (there are 56 classes at six and 456 at seven), reject masks not strongly connected by reachability from vertex 0 in both directions, then apply the path-order test above. Busch excludes all larger strong cores, and the other possibility for 25 is an ordered join of two strong four-vertex height-5 cores, each with \(B=32\). The quotient \(B/2^{|V|}\) multiplies under ordered join and ignores singleton padding. No ratio between the listed 23 and 25 normalized values is a power of 2. Thus the two middle-out height equations have unequal binary run budgets, irrespective of their tail lengths. This does not exclude other compositions, nor does it fill the unresolved general Chan–Pak heights.

Next construction target in this language: find two 23/25 contexts with a genuinely different overlap term whose signed coefficient vector compensates one of \(2q^2,2q^4\), without changing evaluation at 1. Whole-number Zeckendorf decomposition supplies an order to test target prefixes; the residual needs this extra named overlap state, rather than assuming adjacent-free rows are already legal tournament configurations.
