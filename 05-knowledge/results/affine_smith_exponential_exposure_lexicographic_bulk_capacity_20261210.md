# Exponential exposure turns the pinned bulk budget into a lexicographic shift

December 10, 2026. The seminar's finite-exposure joint capacity is a pointwise density bound. In the intermediate regime where the available site budget grows exponentially in address dimension, a different constraint appears: cold filler must satisfy a one-sided symbolic restriction. This gives a sharp bulk/rare programming dictionary, not just another warm/cold construction.

Fix \(p\) and a fixed endpoint distance \(k\ge1\), and let \(d\to\infty\). Put \(w_d=k^{d-1}/(d-1)!\), and suppose the extension length \(t=t_d\) satisfies
\[
 \frac1d\log(tw_d)\ \longrightarrow\ \alpha>0.
\]
Assume that
\[
 c=k e^{-\alpha}-(k-1)\in(0,1).
\]
For \(k=1\) every finite positive \(\alpha\) is allowed; for \(k>1\) this excludes the exposure at which even the all-cold background need not vanish. A deficiency word has digits \(b_i\in\{0,\ldots,p-1\}\), and \(\zeta_i\) is the value of the repeating base-\(p\) fraction starting at position \(i\). This is the normalized rotated deficiency residue. Extend the periodic word in its order of reading.

Define the closed shift space
\[
 \mathcal X_c=\{b:\ \sum_{j\ge0}b_{i+j}p^{-j-1}\le c
                         \text{ at every shift }i\},
\]
and let \(B_p(c)\) be the largest possible mean normalized digit \(\int b_0/(p-1)\,d\nu\) among shift-invariant probability measures on \(\mathcal X_c\). A maximizing measure exists by compactness. Then the exact attainable pairs of limits are:
- a bulk deficiency digit density \(g(x)\) on the Frobenius circle with \(0\le g(x)\le B_p(c)\) almost everywhere;
- **any** finite nonnegative rare-intensity measure \(\mu\) on that circle, independently of \(g\).

Here bulk density means weak limit of \(t^{-1}\sum_i b_i/(p-1)\,\delta_{i/t}\), and rare intensity is the weak limit of the sum of the site hit probabilities at the stipulated endpoint rank. The rank-one bulk drift can be read from the complement of the digit density by the [prefix identity](artin_smith_programmable_drift_and_independent_brownian_components_20261210.md). Where the [inhomogeneous Poisson theorem](affine_smith_full_residue_inhomogeneous_poisson_20261210.md) applies, the programmed intensity gives its repair-process limit as well.

For a very concrete staircase, if an integer \(a\in\{0,\ldots,p-2\}\) satisfies
\[
 \frac{a}{p-1}<c<\frac{a+1}{p},
\]
then \(B_p(c)=a/(p-1)\). Indeed digits greater than \(a\) are individually forbidden as leading digits, while the constant word \(a\) is allowed. For ternary words this includes a range of exposures where at most **one half** of the bulk deficiency can be programmed, even though any finite spatial repair intensity is still possible.

## Necessity: an exposure crosses a lexicographic threshold

At site \(i\) the endpoint weight, on the scale \(w_d\), has exponential rate
\[
 \left(\frac{k-1+\zeta_i}{k}\right)^{d-1}.
\]
Use the [full-residue slice formula](affine_smith_full_residue_inhomogeneous_poisson_20261210.md); its clipped simplex bound gives the uniform relative asymptotic when \(k-1+\zeta_i\) is bounded away from zero, and a monotone upper bound handles smaller values. In this regime \(q=p^t\) makes the lattice error negligible, and the cube-cap correction is exponentially small for fixed \(k\). Thus if the total intensity stays bounded, the fraction of sites with \(\zeta_i>c+\epsilon\) is exponentially small for each \(\epsilon>0\): their rate times \(t\) is exponentially large. On any macroscopic arc, a limit of the empirical distributions of rooted digit shifts is invariant under the shift (moving the arc by one site changes its empirical mass by at most two sites) and is supported on \(\mathcal X_c\). For the latter claim first apply the rare-site exclusion at the root, then shift invariance at each fixed position and take their countable intersection. Its average digit is at most \(B_p(c)\). Testing arcs gives the asserted pointwise restriction on \(g\).

## Sufficiency: cold filler with an arbitrarily small strict margin

The value \(B_p(c)\) can be approached by periodic cold words with a **strict** safety margin \(\zeta_i\le c-\epsilon\), where \(\epsilon>0\) may depend on the approximation. To see this, choose a long block of length \(L\) in an admissible word whose mean is at least \(B_p(c)-o(1)\) (average over an invariant maximizing measure). If it has a positive digit, lower its last positive digit by one and append a fixed zero padding (at least two zeros suffice for the reduction argument). Repeat this modified block. First bound the starts at or before the lowered digit, using only the bound one on the distant replacement tail. A start in the padding then consists of leading zeros followed by a known-safe block start, so its value is at most \(c/p\). A fraction starting at or before the lowered digit has decreased by at least a fixed multiple of \(p^{-L}\): the later replacement tail begins beyond the padding, and can add at most half the decrease. A start after the lowered digit has only zeros through the padding, so it is below \(c/2\). The change in mean is \(O((1+\text{padding length})/L)\). A block with no positive digit is simply zero. Thus strict cold means approximate the full capacity. Mixing cold words with zero filler then approximates every lower prescribed mean on a macroscopic interval; join them using short zero padding to keep their strict margin except within negligible seams.

For the growing dimension choose the cold-word approximation slowly enough that its positive margin \(\epsilon_d\) satisfies \(d\epsilon_d\to\infty\) and dominates \(|\log(tw_d)-\alpha d|\) on the exponential scale (equivalently choose \(d\epsilon_d\gg1+|\log(tw_d)-\alpha d|\)). The whole cold intensity is then \(o(1)\). This slow diagonal choice is possible by using any fixed approximation until \(d\) is large enough, since the discrepancy in the exposure exponent is \(o(d)\).

Now partition the circle into a slowly increasing number of macroscopic bins. In bin \(J\), put a single warm maximal-digit run of length approximately \(\mu(J)/w_d\). Its fraction of all sites tends exponentially to zero, so it does not change the bulk density. Farther than \(C\log d\) from a warm-run seam, its residue is \(1-o(1/d)\) and the site intensity is \((1+o(1))w_d\). The seams have total \(O(\#\mathrm{bins}\log d)\) sites of intensity at most \(O(w_d)\), hence negligible weight; the same seam allowance keeps their digit reads from perturbing cold filler. Warm runs fit into their bins since the bin count increases slowly and \(tw_d=\exp(\alpha d+o(d))\). Approximate both target measures on these refining bins. This constructs \(g\) and \(\mu\) together, even when \(\mu\) is singular or atomic. If the chosen residue happens to be all zero, changing a single digit avoids that invariant address at no limiting cost.

The threshold \(c\) conditions a *digit shift*, not a Gaussian covariance and not a restriction on the geometry of \(\mu\). It records the competition between exponential exposure and the exponential cold-rate discount.


For a computable numerical version of the capacity, maximize the mean digit among length-\(L\) blocks whose every suffix, extended by zeros, has value at most \(c\). Call this finite maximum \(B_{p,L}(c)\). Every admissible infinite word yields such blocks, so \(B_p(c)\le B_{p,L}(c)\). Conversely the same one-lowering and fixed-padding construction turns **any** maximizing finite block into a strictly admissible periodic word, at cost \(O(1/L)\) in its mean. Thus
\[
 B_{p,L}(c)-O(1/L)\le B_p(c)\le B_{p,L}(c).
\]
For rational \(c\) the test on a finite block is entirely rational. For computable \(c\), one may allow a positive rational tolerance \(<p^{-L}/4\) in the suffix test and then use the same lowering; the decrease at the latest possible edited digit plus the fixed zero padding exceeds the tolerance. This gives an explicit finite approximation to the lexicographic bulk budget, even outside the simple staircase intervals.
