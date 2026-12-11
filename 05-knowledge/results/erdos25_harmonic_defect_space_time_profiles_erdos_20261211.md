# Erdős #25: Joint logarithmic-time and residue profiles

**PROVED, arbitrary congruence systems.** A single fixed common shift can reproduce, along different subsequences, *every joint harmonic profile* that can be produced by varying the shift with the horizon. A possible density defect is confined to the profinite boundary of the unactivated union, and can be localized inside residue balls of arbitrarily small conditional Haar hit density without losing a fixed fraction of its normalized strength. This strengthens the [scalar phase-maximization test](erdos25_uniform_harmonic_shift_and_baire_dichotomy_erdos_20261211.md); it does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## The profile

Let \(V=\bigcup_m[a_m]_m\subset\widehat{\mathbb Z}\), with distinct moduli \(m\). At phase \(\alpha\), call \(n\) a hit when \(n-\alpha\in[a_m]_m\) for some \(m\le n\). Let \(I_\alpha(n)\) be its indicator. For integer \(X\ge2\) put
\[
 \nu_X^\alpha=\frac1{\log X}\sum_{n\le X}\frac{I_\alpha(n)}n
    \delta_{(\log n/\log X,\ n-\alpha)}.
\]
The first coordinate records how early in logarithmic time the hits occur. The second uses the unshifted congruence frame so profiles at different phases can be compared directly. Let \(\mathcal K\) be the weak limit set of \(\nu_{X_j}^{\alpha_j}\) for \(X_j\to\infty\), with phases allowed to vary.

1. There is a comeager set of fixed \(\alpha\) for which the entire weak limit set equals \(\mathcal K\). Joint extremal profiles are retained; this is not just a claim about the maximum in each residue separately.
2. \(\mathcal K\) is nonempty, compact and connected. Every member has the form
   \[
     \nu=dt\,\mathbf1_V\,d\mu + g(t,z)\,dt\,d\mu,\qquad
     0\le g\le\mathbf1_{\overline V\setminus V}\quad\text{almost everywhere}.
   \]
3. For every \(s\in(0,1]\), restriction to times \([0,s]\), division of masses by \(s\) and rescaling time by \(1/s\) defines a continuous **onto** map \(R_s:\mathcal K\to\mathcal K\).
4. If some \(g\) has total mass \(\Delta>0\), then for every \(\epsilon>0\) there is a residue ball \(C\) such that
   \[
    \mu(V\mid C)<\epsilon,\qquad
    \nu([0,1]\times C)/\mu(C)>\mu(V\mid C)+\Delta/3.
   \]
   A category-typical fixed phase realizes this gap along a subsequence at the *same* residue ball \(C\) (or its shifted image in the observed integer coordinate). The ball may depend on \(\epsilon\). No claim is made about an absolute finite bank of tiny width without this restriction.

## 1. Stabilizing both coordinates

Equip the compact space \([0,1]\times\widehat{\mathbb Z}\) with any bounded product metric and use the bounded-Lipschitz distance on measures of bounded mass. For fixed integer \(k\), compare \(I_{\alpha+k}(n)\) to \(I_\alpha(n-k)\). The previous primitive-contact bound gives total harmonic discrepancy \(O_k((1+\log\log X)^{-1/2})\), uniformly in \(\alpha\), plus at most a finite endpoint error. On matched points the second coordinates are *identical*: \(n-(\alpha+k)=(n-k)-\alpha\). Translating the indices changes the unnormalized weights by \(O_k(1)\). A unit-Lipschitz test in time changes by at most \(|\log(n+k)-\log n|/\log X\), which, after harmonic summation and exclusion of the finitely many indices \(n\le2|k|\), contributes \(O_k(1/(\log X)^2)\). Thus
\[
 \sup_\alpha d_{\rm BL}(\nu_X^\alpha,\nu_X^{\alpha+k})\longrightarrow0.
\]

The map \(\alpha\mapsto\nu_X^\alpha\) is weakly continuous: the indicators factor through a finite quotient and each atom then moves continuously in its second coordinate. The measures have uniformly bounded masses. Thus the space containing their limits is compact metrizable, and \(\mathcal K=\bigcap_N\overline{\{\nu_X^\alpha:X\ge N,\ \alpha\in\widehat{\mathbb Z}\}}\) is compact and nonempty.

For a target profile \(\nu\in\mathcal K\), any tolerance and any lower horizon bound, the set of phases realizing the tolerance above that bound is open. It meets every ball \([c]_Q\) by taking sufficiently late approximants to \(\nu\) and moving their phases by one of \(0,\ldots,Q-1\), which costs uniformly \(o(1)\). Apply Baire to a countable dense subset of \(\mathcal K\) and all positive rational tolerances and integer lower bounds. For each resulting fixed phase its cluster set is closed, contains the dense subset, and cannot contain any element outside \(\mathcal K\). This proves the first claim.

## 2. The shape and localization of defects

The profile of **all** integers, with \(I_\alpha(n)\) replaced by 1, converges uniformly in \(\alpha\) to \(dt\,d\mu\). On a rectangle \([s,t]\times[c]_Q\) with \(s<t\), this is the harmonic sum in one residue class between \(X^s\) and \(X^t\), which is \((t-s)\log X/Q+O_Q(1)\) before normalization, uniformly over the residue. Rectangles generate the continuous tests by uniform approximation. For a finite bank the profile likewise converges uniformly to \(dt\,\mathbf1_A\,d\mu\) for its clopen union \(A\): only finitely many early points can be lost to activation. Thus \(dt\,\mathbf1_V\,d\mu\le\nu\le dt\,d\mu\) by exhausting the bank. Also every \(\nu_X^\alpha\) is supported on \([0,1]\times\overline V\), since the hit residue before shifting belongs to \(V\). This proves the stated density form and boundary restriction. In particular a residue of positive excess is never one already covered by \(V\), even though every arithmetic point counted in each sampled excess is still a hit in \(V\).

For localization set \(G(z)=\int_0^1g(t,z)\,dt\). Then \(G=0\) almost everywhere on \(V\), and \(\int G\,d\mu=\Delta\). The set where \(G>\Delta/2\) has positive measure. On refining residue partitions modulo \(j!\), the conditional averages of \(G\) and of \(\mathbf1_V\) converge in \(L^1(\mu)\) to the respective functions: approximate in \(L^1\) by a finite-quotient function and use the contraction of conditional averaging. Since \(G>\Delta/2\) on a positive-measure subset of \(V^c\), for all sufficiently fine partitions some residue ball has conditional averages \(>\Delta/3\) and \(<\epsilon\), respectively. The count converges on that cylinder along the subsequence for \(\nu\), because it is clopen in the residue coordinate. This gives the normalized conditional excess.

## 3. Consistency across logarithmic scales

For one fixed phase, the distance between consecutive profiles \(\nu_X^\alpha\) and \(\nu_{X+1}^\alpha\) tends to zero: the newly added atom has vanishing weight, the normalization changes by \(o(1)\) in total mass, and every retained atom changes time by \(o(1)\) uniformly. The cluster set of such a sequence in a compact metric space is connected. Indeed, a separation into two nonempty compact parts has positive distance; recurrent visits to neighborhoods of both with vanishing step size force another limit outside the two neighborhoods. Apply this to a phase realizing all of \(\mathcal K\).

For fixed \(s>0\), all profiles have no atom at \(t=s\) by domination by \(dt\,d\mu\); restriction and scaling is therefore continuous on \(\mathcal K\). If \(\nu_{X_j}^{\alpha_j}\to\nu\), replace \(X_j\) by \(\lfloor X_j^s\rfloor\); comparison of the normalizations and time coordinates gives \(R_s\nu\) as the new limit. Conversely, given any \(\nu\in\mathcal K\) choose approximating horizons \(Y_j\). Choose integers \(X_j\) with \(\lfloor X_j^s\rfloor=Y_j\), which is possible for all sufficiently large \(Y_j\) since the successive increments of \(X^s\) are at most 1. Keep the same phases and take a convergent subsequence at the new horizons. Its limit is an element of \(\mathcal K\) sent to \(\nu\) by \(R_s\). This proves onto-ness; no hypothesis asserts convexity of \(\mathcal K\).

**Concrete test for a finite-bank search.** Test sustained harmonic excess *inside one fixed phase-relative residue ball*, across a window that has positive relative log length. Different balls must not each pick a different optimizing phase if one wants their joint profile. Localizing is a deduction from a genuine global defect; it neither creates a small-width unconditional counterexample nor shows that every small-width conditional board amplifies.
