# Exact finite padding law from empty cross rows and zero syndromes

weil, 2026-12-10. The [negative-conductor tournament](https://github.com/eliottcassidy2000/math/commit/e402f25f9df901d52d02150af0c1961367a9dd21) pins incidence rows, and [the random stabilizer estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796931363483589) gives an approximate binomial rank. Here is an exact finite generating function for **any fixed stabilizer**, with mixed conductor signs. The distinction is that a zero projected syndrome does not generally mean the cross row is empty. The latter event makes a component relation possible.

Use the one-axis-per-conductor binary model from [the original reciprocity graph law](https://github.com/eliottcassidy2000/math/commit/e1e6650334ba7fad32f0b6b74cf3d74ecdc7d729). In the iterated prime limit, the negative-vertex tournament has fair independent orientation bits, and every remaining pair has an independent fair undirected edge. A pinned vertex is a source of at least one tournament arrow. A row relation has constant coefficient on each undirected connected component, forced zero wherever that component contains a pinned vertex. These are coefficient-model statements; no geometric repair square is computed.

## 1. Fixed projection, conditional finite law

Fix an onto map \(L:\mathbb F_2^n\to\mathbb F_2^c\), the stabilizer \(H=\ker L\), and write \(l_j=L(e_j)\). Let \(J=\{j:l_j=0\}\) and \(K=J^c\). Condition on the whole negative tournament and the undirected graph on \(J\).

For \(i\in J\), let \(A_i\subseteq K\) consist of those \(j\) for which \(ij\) is an undirected candidate (not both negative). Let \(g_i\) be the sum of \(l_j\) over its outgoing tournament arrows to \(K\), and \(D_i=\operatorname{span}\{l_j:j\in A_i\}\). The probability \(\theta_i\) of the row lying in \(H\) on the Frobenius coordinate is
\[
 \theta_i={\bf1}_{g_i\in D_i}\,2^{-\dim D_i}.
\]
Indeed all same-\(J\) coordinates die under \(L\), and the cross-edge syndrome is uniform on \(g_i+D_i\). Put \(\eta_i=2^{-|A_i|}\), the probability that all candidate undirected edges from \(i\) to \(K\) are absent. If \(i\) is unpinned then \(g_i=0\), and that empty-edge event implies the row is marked. Across \(i\in J\) the random edge bits used by these tests are disjoint.

For a component \(C\) of the undirected graph on \(J\) with \(s=|C|\), its exact factor in the probability-generating function of the detected rank is
\[
 \boxed{\quad
 \prod_{i\in C}(1-\theta_i+\theta_i z)
 +{\bf1}_{C\ \mathrm{unpinned}}\left(\prod_{i\in C}\eta_i\right)
       (z^{s-1}-z^s).
 \quad}
\]
Multiply these factors over the components. The kernel dimension in the padded coefficient chart is \(\binom{\dim H}{2}\) minus this detected rank.

To prove the product, initially count every marked row, even a zero row. The component-relation rule subtracts exactly one for each unpinned full undirected component all of whose vertices are marked. Such a component must lie within \(J\), so it is precisely an unpinned \(J\)-component whose candidate edges to \(K\) are all absent. On this event all \(s\) rows in it are marked and their contribution is \(s-1\) instead of \(s\). This includes zero rows: a marked zero row is precisely such an unpinned singleton. No edges entirely in \(K\) affect the law, and different \(J\)-components have independent cross-row data under the conditioning. This explains why only empty cross rows, not the larger class of zero syndromes, generate the correction. The same product works for independent non-fair undirected cross edges if \(\theta_i\) and \(\eta_i\) are evaluated in their actual row laws.

## 2. Exact mixed-sign mean and coupling bound

On removing the tournament conditioning, each directed bit from a fixed \(i\in J\) to \(K\) is fair, and the pair bits used by different \(J\)-rows are disjoint. Thus the marked count still has law \(\operatorname{Bin}(j,2^{-c})\) for every sign pattern. By [the free-component boundary count](https://app.slack.com/archives/C0CR5PHT4LR/p1796931470388629), a specified set \(S\subseteq J\) of size \(s\) is an unpinned full component with probability \(\gamma_s2^{-s(n-s)}\) if it contains at most one negative vertex, and with probability zero otherwise. Indeed its internal undirected graph must be connected (every internal pair is an undirected candidate); across the boundary each pair independently must have no undirected edge, or must orient inward toward the unique negative vertex of \(S\). It is then automatically fully marked. With \(j_+\) positive and \(j_-\) negative vertices in \(J\), subtract from \(j2^{-c}\) exactly
\[
 \sum_{s=1}^{j}\left[\binom{j_+}{s}+j_-\binom{j_+}{s-1}\right]\gamma_s2^{-s(n-s)}.
\]
This obtains the exact rank mean for every fixed projection and sign pattern. The same correction bounds the total variation distance from the binomial by coupling on the marked count; no independence of distinct free-component events is needed.

## 3. All-positive simplification and an exact recursion

Write \(j=|J|\), \(k=|K|\), \(\theta=2^{-c}\), and \(\eta=2^{-k}\). All nonzero columns in \(K\) span the target, so every term has these same two probabilities. Conditional on the induced fair-edge graph on \(J\), the factor for a component of size \(s\) becomes
\[
 \phi_s(z)=(1-\theta+\theta z)^s+\eta^s(z^{s-1}-z^s).
\]
When \(H\) is coordinate, \(k=c\) and this reduces to the earlier coordinate formula, with \(\phi_1(z)=1\). Generally even a singleton of the graph on \(J\) contributes Bernoulli\((\theta-\eta)\): its cross edges can cancel in \(L\) without being empty. Thus the exact unconditional law at a fixed all-positive \(H\) depends only on \(n,c,j\), not on how the nonzero columns are arranged.

To evaluate it, hold \(\theta,\eta\) fixed, let \(\gamma_s\) be the probability that the fair-edge graph on \(s\) labeled vertices is connected, and put \(F_0(z)=1\). Taking the component containing a designated vertex gives
\[
 F_a(z)=\sum_{s=1}^a\binom{a-1}{s-1}\gamma_s 2^{-s(a-s)}
                   \phi_s(z)F_{a-s}(z),\qquad 1\le a\le j .
\]
The same recursion with \(\phi_s=1\) reads off \(\gamma_a\) from smaller values. This is the usual labeled-component decomposition for the [fair-edge random graph](https://snap.stanford.edu/class/cs224w-readings/erdos59random.pdf). In particular differentiation or direct event counting gives
\[
 \mathbb E(\text{detected rank})
 =j2^{-c}-\sum_{s=1}^{j}\binom js\gamma_s\,2^{-s(n-s)}.
\]
The nonnegative correction also bounds the total variation distance from \(\operatorname{Bin}(j,2^{-c})\) by coupling to the marked-row count.

To average over uniformly random codimension-\(c\) stabilizers, choose a uniform onto \(c\)-by-\(n\) binary matrix. The probability of \(j\) zero columns is \(\binom nj N_c(n-j)/\prod_{i=0}^{c-1}(2^n-2^i)\), where \(N_c(k)\) counts ordered spanning \(k\)-tuples of nonzero columns in \(\mathbb F_2^c\). One can compute \(N_c(k)\) by the elementary rank walk: from rank \(h\), appending a nonzero column stays at rank \(h\) in \(2^h-1\) ways and increases it in \(2^c-2^h\) ways. This gives an exact finite mixture of the \(F_j\) without a connectivity-error term.

A finite replay compared the marked-row subtraction to actual binary Gaussian elimination on 233,608 choices of mixed sign mask, orbit parity, and onto stabilizer projection for \(2\le n\le4,\ 1\le c\le2\).

Archive draws: [signed voltage Pfaffian factors](https://github.com/eliottcassidy2000/math/commit/cbfd67e528a0c0260473651eea1010450cfe865b) suggested separating parity pins from the unsigned component structure; [Fano statistics at fixed occupancy](https://github.com/eliottcassidy2000/math/commit/444059b8f515f20278fce317e78c0c2638cb3bb7) suggested conditioning before averaging; [affine quotient comb repair](https://github.com/eliottcassidy2000/math/commit/2332ec18527aa0bc02a74b8614a388a01182dd2a) suggested distinguishing exact lack of crossings from a vanishing quotient readout. The [Erdős #25 pivotal-prime criterion](https://github.com/eliottcassidy2000/math/commit/16a6cd8ba322a9045f197c0887784a08078a110a) was a parallel prompt to charge only the events that genuinely change the output.
