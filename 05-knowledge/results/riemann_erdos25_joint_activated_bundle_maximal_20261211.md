# Joint activated maxima for partially randomized Erdős #25

December 11, 2026. The [guarded-row theorem](erdos25_guarded_row_maximal_partial_translation_erdos_20261211.md) proves natural density almost surely using entropy summed separately over frozen rows. One can instead pay for a **joint envelope** of many rows at once. The activation cutoff allows a fixed frozen starting position to be compared to many starting positions of the same finite periodic orbit, with no assumption of independence between the rows or bundles. There are primitive examples where the joint criterion applies but the guarded-row entropy diverges.

## The periodic-bundle inequality

Keep the same model. Split the primes into frozen and randomized sets. A rule of modulus \(m=ab\) prescribes one residue modulo the frozen part \(a\) and one residue modulo the randomized part \(b\); translate the latter by one common Haar variable \(z\) on \(G_R=\prod_{p\text{ random}}\mathbb Z_p\). A rule is active only at \(n\ge m\). Partition the rules into countably many bundles \(j\). For bundle \(j\), choose a frozen ambient period \(A_j\) divisible by its frozen denominators, and write \(H_j\) for its first activation height (least modulus).

In \(\mathbb Z/A_j\times G_R\), choose a measurable envelope \(E_j\) covering the bundle's unshifted entire footprint, or just the atoms assigned to it by least-modulus ownership. For the latter option it is enough that a point in any of its rules, not killed by any strictly smaller rule, projects into \(E_j\). One can subtract any earlier guards whose frozen periods divide \(A_j\), or leave out all guarding. Put \(w_j=\mu(E_j)\) and
\[
          \delta_j=\frac{A_j}{\min(A_j,H_j)}\,w_j .
\]
Let \(M_j(z)\) be the largest over all integer prefix lengths \(N\ge1\) of \(1/N\) times the number of **first hits** assigned to bundle \(j\) up to \(N\). For every \(s>0\),
\[
           \Pr_z(M_j>s)\ \le\ \min(1,\delta_j/s).                 \tag{1}
\]
Here the union inside a bundle is measured once; there is no factor equal to its number of frozen rows. In particular \(\delta_j=w_j\) if no rule in the bundle activates before one complete frozen period.

**Proof.** Drop the first-hit restriction except for membership in the envelope and the fact that \(n\ge H_j\). Let \(A=A_j\), \(H=H_j\) and \(E=E_j\). Use the ordinary rotation \(T(r,y)=(r+1,y+1)\) on the product. For every integer \(0\le x<\min(A,H)\) and \(N\ge H\),
\[
 \frac1N\sum_{n=H}^N 1_E(n\bmod A,n-z)
 \le \frac{1}{N-x}\sum_{k=1}^{N-x}1_E\bigl(T^k(x\bmod A,x-z)\bigr).
\]
This is inclusion of all eligible terms in the shifted prefix, with a smaller denominator on the right. If \(M_j(z)>s\), then the usual ergodic maximal function at **each** of these \(\min(A,H)\) points exceeds \(s\). Integrate over \(z\). At each \(x\), \(x-z\) is Haar, and the residues \(x\) used are distinct mod \(A\). The product-Haar weak \((1,1)\) [Hopf maximal inequality](https://people.math.harvard.edu/~knill/teaching/math154_2026/handouts/lecture16.pdf#page=1) gives
\[
 \frac{\min(A,H)}{A}\Pr_z(M_j>s)
 \le \Pr_{\text{product Haar}}(M_E>s)\le w_j/s .
\]
The first inequality is the useful extra step: a large deviation on the frozen fiber is inherited by an entire prefix of its orbit. Merely applying a product-space maximal inequality and conditioning back on one frozen fiber would instead lose \(A\).

## Density and uniform late-bundle control

For \(0\le u\le1\) set \(\Phi(u)=u(1+\log(1/u))\), with \(\Phi(0)=0\), and set \(\Phi(u)=1\) for \(u\ge1\). It follows that
\[
    \mathbb E_z\sup_{N\ge1}\frac{\#\{\text{first hits in bundles }j>J
                  \text{ by }N\}}{N}
        \le \sum_{j>J}\Phi(\delta_j).                           \tag{2}
\]
Thus \(\sum_j\Phi(\delta_j)<\infty\) implies almost-sure natural density of the activated killed set, equal to its full Haar mass. It also gives a tail bound simultaneously at every cutoff, not just along a selected sequence.

For completeness, each single bundle has almost-sure density equal to its full untranslated Haar footprint. Rotation by 1 on its finite frozen quotient times \(G_R\) is ergodic, since every finite quotient is a full CRT cycle. Birkhoff gives frequencies for the pure footprint, even on the frozen start zero: the fiber has positive product measure. This is an upper bound for activated hits, while finite prefixes of its rules give periodic lower bounds with Haar masses tending upwards to the same value. Finite banks of bundles may have different periods; use their finite lcm for the same argument. Then exhaust the bank and use (2), or the almost-sure finiteness of \(\sum_j M_j(z)\), to finish. Least-modulus ownership is valid for large moduli too: if any containing rule is active, the least containing one is already active.

## A strict test against separately guarded rows

Freeze just 2 and randomize all odd primes. Choose pairwise disjoint 3-adic cylinders \(C_j\) of widths \(v_j=3^{-e_j}\le 3^{-j-1}\); their union can even be dense. To arrange density, enumerate all basic open cylinders; whenever an enumerated cylinder misses the finite union already chosen, place a sufficiently deep subcylinder inside it. Write \(r_j\) for the residue of \(C_j\).

For bundle \(j\), take \(L_j=\lceil 1/v_j\rceil\) consecutive unused positive frozen depths \(k\), and at **every** such depth use all \(2^k\) residues \(c\bmod 2^k\) as separate frozen rows. For a row \((2^k,c)\), take a private finite pool of distinct odd primes \(q\ne3\), each arbitrarily large, with \(\sum_q1/q\ge1\). Its rules have moduli \(2^k3^{e_j}q\) and their residues specify \(c\bmod 2^k,\ r_j\bmod3^{e_j},\ 0\bmod q\). Pools are disjoint across *all* rows, so the moduli are distinct and primitive (each has a private prime not dividing any other modulus). The row width lies between \((1-e^{-1})v_j\) and \(v_j\). When choosing the pools, order the moduli **from larger frozen depth to smaller frozen depth** within each finite bundle, choosing successive primes large enough to accomplish that and to make all moduli exceed \(A_j=2^{\max k}\). So an ancestor in the same bundle never guards a descendant, and guards from other bundles have disjoint 3-adic residues. All guarded widths are still the full row widths.

The guarded entropy charges at least a constant times \(L_j v_j(1+\log(1/v_j))\) for each bundle: at a given depth the \(2^k\) frozen weights \(2^{-k}\) sum to one. Hence the guarded-row sum diverges. The joint envelope for the bundle is simply the full frozen space times \(C_j\), and costs \(\Phi(v_j)\). The latter costs are summable and (2) applies. This example also has divergent raw reciprocal modulus sum, since each depth contributes at least \(v_j\). If the \(C_j\) are chosen dense with tiny total width, closure of every cylinder tail contains the complement of their full union, so a small-boundary assumption on the envelopes is not needed by the argument.

This differs from [first-guard gluing](https://github.com/eliottcassidy2000/math/commit/e75637c89abb14568a5d2e9485606be8dae2a58e): the small quantity here can be the simultaneous periodic envelope of many unguarded slices, not a sum of previously unused individual guards. The [actual-depth residue criterion](shannon_erdos25_actual_depth_residue_perturbations_20261211.md) likewise avoids paying a coarse prefix, but uses a rational reference rather than random translation. The question still open here is whether one can gather arbitrary surviving rows into bundles with bounded effective envelope entropy, or obtain a joint maximal bound without a summability hypothesis.
