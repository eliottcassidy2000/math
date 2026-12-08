# Pollock and Erdős #50: slicing, overlap, and absolute targets

Three proof checkpoints:

1. [Pair selectors](PAIR-SELECTORS.md). Two summands cover every congruence class for tetrahedral, octahedral and square-pyramidal numbers. At large prime-power targets exactly two summands force a divisor at the right scale and then a Pell equation for the first and third families, while the second family misses every prime power with base above 36. Finite-field correlation is an elliptic curve trace; over the integers the coordinate inverted in that chart must be an actual divisor.
2. [Two clocks](TWO-CLOCKS.md). Two symmetric pairs and one freely chosen term leave a binary norm. A single dyadic clock gives exactly \(\Theta(X/\sqrt{\log X})\) distinct targets up to \(X\), despite full dyadic residue coverage. The \(2^a3^b\) clock gives positive lower density for the same five-term recipe in both the tetrahedral and octahedral families, by bounding the pairwise overlap of competing absolute centers.
3. [Prime-star tangents](PRIME-STAR-TANGENTS.md). For Erdős #50, every finite-positive derivative candidate forces the same flat tangent in the weighted prime head through \(h^{-\alpha}\) for every \(\alpha>30/43\). The Volterra equation restores the amplitude; preserving only mean-zero probes would not suffice. Conditioned on the supposed microscopic landing, the prime labels in the removed finite band retain the unconditioned limiting Poisson law on logarithmic scales.

None of these resolves the remaining Pollock universality questions or Erdős #50. The technical bridge is what information is lost by pooling alternatives. Pollock requires a second moment for the *landing sets*, not just counts of residue channels. For #50 one must instead recover the *first moment* of a flat limiting tangent after proving that high-prime edits do not change its shape. In both cases the extra observable isolates exactly the amount of information the first comparison cannot see.

## Supplement: the five-term two-clock recipe has positive lower density in every fixed progression

Fix \(N\equiv a\pmod m\), with \(m=m_{23}m_0\), where \(m_{23}\) is \(2,3\)-smooth and \(m_0\) is coprime to 6. Restrict the bank in the two-clock proof to centers divisible by \(m_{23}\). This discards only boundedly many small \(b\) and no large-scale \(a\)-exponents needed by that proof; more precisely one may restrict \(b\) to \([v_3(m),\lfloor(\log_3 T)/2\rfloor]\), and then \(2^a\ge \sqrt T\) for the corresponding dyadic exponents. The bank still has the required cardinality and separation.

For each \(q\), choose \(u\) with \(H_q(u)\equiv a\pmod {m_{23}}\). This is a single class of \(u\bmod m_{23}\) by the permutation used in the proof. Also require \(a-H_q(u)\not\equiv0\pmod p\) for each \(p\mid m_0\). At most three classes of \(u\bmod p\) are excluded, since \(p\ge5\) and the leading coefficient of \(U\) is a unit. CRT leaves \(\gg_m q\) choices of \(1\le u\le q\). In each such channel take the norm correction \(k=x^2+y^2\le q^2/4\) with
\[
k\equiv (a-H_q(u))(cq)^{-1}\pmod {m_0},
\]
a unit residue. The inversion is legal since \(q=2^a3^b\) and \(c\) is 1 or 4.

For any odd fixed \(M\), every unit residue mod \(M\) contains \(\gg_M Y/\sqrt{\log Y}\) distinct norms \(x^2+y^2\le Y\). Here is a lower-bound argument using only the ordinary norm count. First there are \(\gg_M Y/\sqrt{\log Y}\) norms coprime to \(M\). Strip all prime powers supported on \(M\) from each norm, which preserves the sum-of-two-squares condition (inert primes already have even exponents). The contribution from stripped factors \(s>B\) is at most
\[
O\left(\frac{Y}{\sqrt{\log Y}}\sum_{s>B}\frac1s+Y^{3/4}\sum_s s^{-1/2}\right),
\]
splitting at \(s=\sqrt Y\), with sums only over factors supported on the finitely many primes dividing \(M\). Choose a large fixed \(B\). The remaining finitely many \(s\) map into the norms coprime to \(M\) up to \(Y\), proving the bound with a constant loss. Next the norm from \((\mathbb Z/p^e\mathbb Z)[i]\) is onto the unit group for odd \(p\). Mod \(p\) this is either the split product or the finite field norm; lift by the nonzero partial derivative at a unit output. CRT gives, for each pair of unit classes \(b,d\bmod M\), a fixed positive integer norm \(C_b\equiv d/b\bmod M\). One residue \(b\) carries at least a fixed fraction of the coprime norms up to \(Y/\max_b C_b\). Multiplying those by \(C_b\) sends distinct norms into the desired class.

Thus each \(\mathcal A_q\) retains \(\gg_m T^3/\sqrt{\log T}\) targets in the requested progression, since separate \(u\)'s give disjoint residues mod \(q\). The old pairwise intersection upper bound applies unchanged to subsets of \(\mathcal A_q\). The same second moment proves \(\gg_m T^3\) union targets in that progression. This is positive *relative* lower density for every fixed progression, not a bound uniform as \(m\) grows and not a density-one statement. In particular a fixed modular obstruction cannot explain the remaining range problem for this recipe.
