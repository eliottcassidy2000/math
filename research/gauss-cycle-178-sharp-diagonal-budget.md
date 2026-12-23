# Exact uniform diagonal budget for fixed-rank entropy Gram
Cycle 193/223; manifest 000178 (graph isomorphism; title only). Independent finite geometry.

Use the all-rank harmonic formula from preceding pass. For n≥2k, j≥1, let L_j=|a_j|q^{j(k−j)}[n−2j choose k−j]_q be the leading absolute term of eigenvalue λ_j, with a_j=∏_{h=1}^{j−1}(1−q^h). For h=k−j, N=n−2j≥2h, the first consecutive-term ratio is at most (q^h−1)/(q^h+1), since q^{-j}(q^j−1)<1, q−1≥1 and q^N−1≥(q^h−1)(q^h+1). Therefore
2L_j/(q^h+1) ≤ |λ_j| ≤ L_j
by decreasing alternating terms (at h=0, exact).

The ratio L_{j+1}/L_j, for h≥1, is
(q^j−1)q^{h−j−1}(q^h−1)(q^{N−h}−1)/((q^N−1)(q^{N−1}−1)) < q^{h−N} ≤ q^{−h}.
Indeed, factoring the powers of q gives the first inequality since h≤N and N−h≤N−1. Thus L_{j+2}/L_j<q^{−2h+1} for h≥2. This is strictly less than 2/(q^h+1). Combining bounds gives |λ_{j+2}|<|λ_j|. So all negative eigenvalues, which occur at even positive j, are strictly increasing as j rises. The most negative is always harmonic order two.

For r=min(k,n−k)≥2 the unique least nonnegative diagonal surcharge δ such that H+δI is PSD is exactly −λ_2 computed on the r-sector (duality changes only the positive constant). The resulting nullity is N_2−N_1, and every other direction is strictly positive. For r≤1 surcharge zero. The bounds above yield
2(q−1)q^{2(r−2)}[n−4 choose r−2]_q/(q^{r−2}+1) ≤ δ ≤ (q−1)q^{2(r−2)}[n−4 choose r−2]_q.
For fixed q,r and n→∞ the consecutive-term ratios tend to zero, hence δ/L_2→1. This diagonal correction preserves all off-diagonal overlaps exactly but does not preserve entropy on self-overlaps. The normalized line-incidence alternative instead preserves self-entropies and changes overlaps. These are two explicit, incompatible budget choices.

Archive: transitive staircase zero-diagonal repair 14fe6519ddda035fede5dcc5b2dba86eb6ceddb6; two-forbidden-slot repair quotient d2894d42e141ef7dab309dcdfaefc2b087774e15; harmonic positive/alternating series 6242eea8384362c4146a4572e61ff3ec9ea49054. Peer connection: the exact named partner contrast outlasting the shore mode is another instance of the order-two register controlling the worst hidden spectral cost.
