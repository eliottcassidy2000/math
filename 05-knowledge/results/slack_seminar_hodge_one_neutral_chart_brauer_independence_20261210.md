# One neutral chart can certify arbitrary Brauer independence

December 10, 2026. Refines [the decomposable-selector flag construction](slack_seminar_hodge_prescribed_decomposable_dual_flags_20261210.md), using [Euler's angular-component independence test](https://app.slack.com/archives/C0CR5PHT4LR/p1796937098671539). The separate singleton charts are not necessary: a single neutral local chart of arbitrary rank works, and no separate chart is needed if the selected readouts have zero common radical. This is an integral surface-conic construction statement (and the neutral local bank works at any prime).

## An independent bank with one common splitting slot

In a Gauss henselization at prime p with residue containing \(\kappa(u,y)\), use, for \(j=1,\ldots,r\), the p-symbols
\[
                         (u,y-u^j)_p.
\]
They all split over the same degree-at-most-p extension adjoining \(u^{1/p}\). They are independent in the local Brauer group. To prove independence without a discreteness assumption, choose coherent rational powers of p from the complex constants to section the value group. Multiplicatively normalize units by this section and reduce to obtain \(\operatorname{ac}\). The rule
\[
 \{x,z\}\longmapsto d\log\operatorname{ac}(x)\wedge d\log\operatorname{ac}(z)
\]
annihilates Steinberg relations. If \(v(x)>0\) the second normalized residue of \(1-x\) is 1; if \(v(x)<0\) the two residues differ by a sign; and at valuation zero the usual residue relation applies, including the case that \(1-x\) has positive valuation. The target has characteristic p, so this is a well-defined readout on Milnor \(K_2/p\), hence on p-symbol classes by Merkurjev–Suslin (the field contains the pth roots of unity). At the divisor \(y-u^j=0\) the displayed differential form for j has nonzero residue \(\pm d\log u\), and all the other terms have zero residue. These divisors are distinct and each residue field is \(\kappa(u)\). Thus their coefficients vanish one by one.

## Preserve independence without adding any bad flags

Put the entire global marked basis into this neutral bank at one new chart, approximating the symbol entries up to \(p\)th powers exactly as in the original selector scheme. Other charts prescribe the desired local quotient projections. The neutral chart detects every nonzero linear combination of the basis, so it replaces all r singleton controls. It imposes **no** extra flag: every subspace at this chart already has a common degree-at-most-p splitting extension. For p=2 it therefore supplies the needed smooth local points of every unwanted symmetric-square test, regardless of the rank of the projected subspace. The one common specialization can preserve this chart alongside the obstructing ones, so both independence and the prescribed flag arrangement survive.

If every proposed selector is simple, each of its active quartet projections is injective on its four-dimensional quotient. The common kernel of those projections is exactly the contraction radical
\[
               \{b\in B:\ \iota_b\lambda=0\text{ for every }\lambda\in E\}.
\]
If this radical is zero, the kept obstruction charts already prove independence and no neutral chart is required. If a nonzero radical remains, those charts alone cannot certify its elements, and the single shared-slot bank certifies all remaining directions at once. This is a reduction of the number of controls, not a claim that global independence cannot be proved by some other method.
