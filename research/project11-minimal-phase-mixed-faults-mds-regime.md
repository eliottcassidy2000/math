# Minimal-phase mixed faults in arbitrary rank: the exact MDS regime

Extend the [rank-two minimal-phase mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/a5a99a0037d24e64c41728b3e3bbc2f16bb4ab2f/research/project11-rank-two-calibration-two-candidates-optimal-bank-census.md). With h=r+1 distinct available phases per physical covector, full projective family over F_q, dimension d≥2, e wrong replies and s visible erasures, every adaptive departure test requires at least
[
(r+1)(d+2e+s).
]
Whenever d+2e+s≤q+1, this is also the exact **fixed and adaptive** price. More generally, the fixed price attains this lower bound if and only if the allowed labels contain the columns of an [n,d,2e+s+1] MDS generator with n=d+2e+s. The adaptive lower bound remains valid without this fixed-bank hypothesis.

## Lower bound: the nuisance can delay every error until completion

For each label, answer zero at the first r queried phases. On its completing phase t, the true answer for slope a under this convention is (a\prod_{j=1}^r(t-t_j)), a known nonzero multiple of a. This comes from the degree-r polynomial with the stipulated roots and leading coefficient. Until completion the nuisance can absorb all replies regardless of the slope; any uncompleted label can be interpolated consistently at the end. So a label-level erasure or lie can always be imposed on its completing physical query, even on an adaptive path.

At label level erase the first s completions, then return truthful zero on the next d−1. Their common kernel contains a nonzero departure u. From there couple the zero and departing inputs for the next 2e completed labels by splitting any disagreements between the two allowable lie budgets. Both inputs fit the entire transcript; at least one additional completed label is required. Each completion on this branch costs r+1 distinct physical reads. This proves the lower bound even if directions are repeated or are chosen with feedback.

## Attainment and the criterion for a fixed bank

For n=d+2e+s≤q+1 take n distinct extended Reed–Solomon columns: at finite t use ((1,t,\ldots,t^{d-1})\), and at infinity use the final coordinate column. Any d are independent by Vandermonde, also when one column is at infinity. They have distinct projective labels because d≥2. Read every phase of each selected label. A damaged block can corrupt one apparent coefficient or supply one erased symbol; treating any block with an erasure as erased only overestimates the damage. The code's distance is n−d+1, so it corrects the given faults and decides whether u=0.

Conversely a partial label in a fixed bank is useless for distance, since degree below r can match all its queried phases. On a full label the minimum disagreement between genuine and departing responses is exactly one when its slope is nonzero. The independent nuisances allow these minima simultaneously, so the fixed bank has precisely its slope code's distance. With n useful labels at the lower-bound cost, that distance must be at least 2e+s+1; the Singleton bound makes this exactly the MDS condition. This does not say a non-MDS menu cannot attain the adaptive lower bound: feedback can select different sets of labels on different transcripts, as already happens in the [one-lie high-dimensional calibration example](https://github.com/eliottcassidy2000/math/blob/d26a4b320f5e673459b46e5022ecd93082d59a09/research/project11-hidden-polynomial-calibration-one-lie-all-phases.md). The [quinary guard bank](https://github.com/eliottcassidy2000/math/blob/8c69f7e814bbc78d0e46e9093e98d5ca38f14d72/research/gilbreath-248-combined-guard-quinary-all-fault-budgets.md) uses the rank-two code without calibration overhead; its modular witness constraints are separate.
