# Fixed cross-ratio probes have an exact error-and-erasure budget

**Proved.** In the marked four-factor cross-ratio family at p^a, let t be the number of arbitrary wrong **whole-form** reports and s the number of flagged erased reports. Put δ=2t+s+1. For a≥2 the exact number of fixed full polarization probes is
$$
(p-2)p^{a-2}\Big[p\left\lceil\frac\delta2\right\rceil-1_{\delta\ {m odd}}\Big].
$$
At a=1 replace the multiplier (p−2)p^(a−2) by 1 and replace the p inside the bracket by p−2. The single possible value at p=3,a=1 needs no probes. Thus at p=3,a=2 one unknown wrong report needs five probes, versus two without errors. The upper bound uses only calibrated shears; the lower bound allows a full symmetric form on repeated factors.

This extends [the exact noiseless fixed-bank result](https://app.slack.com/archives/C0CR5PHT4LR/p1797050464144909) and [the calibrated shear](https://github.com/eliottcassidy2000/math/commit/84bf0d6333f64ec0eb80b65bc5adf0bc46eb2618). It transfers the distance logic of [Rule 30 mask checks](https://github.com/eliottcassidy2000/math/commit/310c97321e33c980c3bb384153c81fa75c30eac8) to a larger-alphabet, nonbinary physical probe. It does not address adaptive faults or bit errors within the report.

## A full form marks at most one last-digit candidate

In the Smith calculation for the fixed rows plus one moving row, the j-th read after constant offsets has the form
$$
g_j(\lambda)=\min\left(a,\min_i\big[v_p(L_i(\lambda))+\max(e_i-e_j,0)\big]\right)
$$
for integral affine L_i, with e_j increasing. See the [last-digit argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797050464144909). On a parent ball mod p^(a−1), a term can change below the clipping level a only if it has unit slope, zero shift, and its center is in the ball; every other changing term remains at least a. If g_j actually varies on siblings then one such term has valuation a−1 except at its unique leaf and g_j rises to a on that leaf. Its global level-a set is thus that singleton. The level-a sets of the g_j are nested, so every last-digit distinction made by one full form is at the same single leaf globally. At primes different from p the gluing has no variation. A report may carry other information about different parents, but it cannot differentiate two unmarked siblings.

## Exact counts with adversarial reports

Within a parent with m≥2 leaves, let q_i count how many probes mark leaf i. Reports for siblings i,j differ in at most q_i+q_j positions (in fact each actual marking here singles its leaf out). Correcting t wrong reports and s known erasures is possible iff all distinct response vectors have Hamming distance at least δ=2t+s+1: after s differing positions are erased, a separation of at most 2t can be split between two error patterns.

Consequently q_i+q_j≥δ for all i≠j. If δ=2u, summing pair inequalities gives ∑q_i≥mu, achieved by all q_i=u. If δ=2u+1 and min q_i≥u+1, the total is ≥m(u+1). Otherwise call the minimum u−v with v≥0: every other q_i is ≥u+1+v, giving total ≥m(u+1)−1+(m−2)v. Exactly m(u+1)−1 is attained with one weight u and the rest u+1. Each probe marks at most one leaf across all parents, so sum these independent minima. The number of parents is (p−2)p^(a−2) at depth a≥2, each with m=p. The root at a=1 has m=p−2.

For sufficiency, actually probe each leaf with the stated multiplicity via its calibrated shear, whose read is min(a,v_p(λ−leaf)). Siblings have distance exactly q_i+q_j. Distinct-parent candidates are distinguished by **every** probe centered in either of their parents: one read is ≥a−1 and the other <a−1. The total probes in either parent is at least δ because that parent has at least two leaves. Thus pairwise distance δ holds globally. One may regard multiplicities as separate physical reads; if distinct forms are required, multiply repeated forms by distinct prime-to-p positive integers to preserve each relevant p-primary response.

## Exact replay

Checked 233,919 candidate-pair distances for p=3,5,7, a=1,…,3 and target δ=1,…,7, by evaluating the actual prefix valuation at every chosen center. In every nontrivial family the minimum distance was exactly δ. At p=3,a=2 the budgets along δ=1,…,7 are 2,3,5,6,8,9,11.
