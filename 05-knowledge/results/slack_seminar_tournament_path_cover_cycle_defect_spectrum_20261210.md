# Higher path-cover entropy is the odd-cycle defect polynomial

Dec 10, 2026. This is a spectrum refinement of [Nemenyi's multiport merge](https://app.slack.com/archives/C0CR5PHT4LR/p1796946605864999) and [Shannon's two-port bound](https://github.com/eliottcassidy2000/math/blob/cd955dd088417ca246974444d6f9f0cc977f91a6/05-knowledge/results/shannon_chan_pak_18_vertex_separator_and_merge_law_20261210.md). Use the odd-cycle expansion for the Hamilton count from the [Rédei–Berge theorem in power-sum form](https://arxiv.org/abs/2307.05569).

For an n-vertex tournament T put \(P_k\) equal to its ordered k-path-cover count, with empty bins allowed, and \(H=P_1\). Let \(\mathcal C\) run through vertex-disjoint packings of directed odd cycles of length at least three. Put \(d(\mathcal C)=\sum_{C\in\mathcal C}(|C|-1)\). Then
\[
 P_k=\sum_{\mathcal C}2^{|\mathcal C|} k^{n-d(\mathcal C)}.
\]
Indeed, color the bins by k colors and expand the Hamilton count on each color class by its odd-cycle formula. A packing is allowed exactly on assignments making each selected cycle monochromatic. Its cycles and isolated vertices then jointly have \(n-d(\mathcal C)\) independent color choices. This is also the principal specialization of the Rédei–Berge symmetric function, not a new claim about its power-sum expansion.

Thus \(P_k/(k^n H)\) is the exact Laplace transform, at \(\log k\), of the lost-coordinate count d under the probability measure \(2^{|\mathcal C|}/H\). It is not an independent extra count for each added port. If \(C_3\) is the number of cyclic triangles, the first two masses of this spectrum are \(1/H\) at zero and \(2C_3/H\) at two. For \(k\ge2\) this gives the explicit improvement
\[
 \frac{P_k}{k^nH}
 \le \frac1H+\frac{2C_3}{Hk^2}+\frac{H-1-2C_3}{Hk^4}
 \le \frac1H+\frac{1-1/H}{k^2}.
\]
For any nontransitive tournament, \(H\ge3\), so in fact
\[
 \frac{P_k}{k^nH}\le\frac13+\frac{2}{3k^2}.
\]
This uniform gap from the transitive value is sharp: take a directed triangle and any transitive segments before and after it. Conversely equality for k≥2 requires \(H=3\), hence exactly one cyclic triangle by the expansion. Any outside vertex must dominate all or lose to all of that triangle, since a mixed relation would make another directed triangle. Every dominator must precede every dominated vertex, or their reversed edge completes another triangle with a triangle vertex. The two outer teams are individually transitive for the same reason. This gives precisely the sharp family.

Finally \(\lfloor n/2\rfloor+1\) distinct positive k readings determine the entire defect distribution by interpolation in \(k^{-2}\); a single reading at an integer \(k>H\) also suffices by base-k decoding of the nonnegative coefficients of the displayed polynomial (use \(k>n!\) if H is unknown). This does not recover individual cycle lengths inside an equal-defect term, nor imply that efficient coprime separators have unbounded rate.
