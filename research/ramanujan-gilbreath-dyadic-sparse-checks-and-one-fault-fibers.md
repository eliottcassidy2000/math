# Sparse checks and exact one-fault aliases across dyadic bands

The [common-window dyadic run law](https://github.com/eliottcassidy2000/math/blob/7f79f7e101f92e69e63d0cc8308d8a83d455bda4/research/gilbreath-dyadic-parity-run-joint-lag-exact-law.md) gives the joint rank for constant words. Here arbitrary words have a **sparse complete check bank**, and two bands admit an exact classification of which one wrong report can be located. The results concern endpoint parity observations; they are not a proof of Gilbreath or a model of the statistics of primes.

## One shortest online check per dependent report

Use the same interval I of length L for every start. Let d₁<⋯<d_r be powers of two, and write E_i(x) for the report at lag d_i and start x. At insertion of band i>1 let h_i=d_i/d_(i−1). For every x with x and x+(h_i−1)d_(i−1) in I, use the check

    E_i(x) = XOR_(j=0,…,h_i−1) E_(i−1)(x+j d_(i−1)).

It telescopes on site bits. Every new larger-lag report not covered by those checks has a fresh target: it lies strictly to the right of I+d_(i−1), hence outside all previous site intervals. These new targets are distinct. Thus uncovered reports are independent coordinates, while each covered report is determined by exactly its displayed check. Inductively this is a complete independent dependency basis for **arbitrary** words, not only constant ones. It gives the same rank L+Σ_i min(L,d_i−d_(i−1)).

The support size h_i+1 is optimal **online for isolating one report**: express that particular report using only previously read bands, not other new-band reports. Any such representation has an old-edge path between its two sites, since the boundary of the old-edge subgraph is just those two sites. Every old edge has length at most d_(i−1), so the path needs at least h_i edges. Consecutive dyadic levels reduce this to literal triangle checks.

## Exactly which single wrong reports alias

For two bands d and hd, consider one residue strand modulo d. The active coarse starts having all h fine edges inside the common block form t consecutive positions after dividing indices by d. Number those checks 0,…,t−1. A single flipped coarse report at active j has singleton syndrome {j}; an inactive coarse report has empty syndrome. The fine reports appearing in checks are indexed by k=0,…,t+h−2. Their syndrome is the interval

    [max(0,k−h+1), min(k,t−1)]

of check indices. Other fine reports also have empty syndrome. This formula is complete because the check bank is complete; two flipped slots give distinguishable corruptions for every valid input exactly when their syndrome columns differ. If their columns agree, their difference is a valid edge word, so no universal decoder can separate the two faults using only these reports. A zero column aliases with no fault.

For t≥2 the two end coarse reports each alias with the corresponding end fine report. All interior coarse reports have distinct singleton syndromes. Fine reports with at least two checks have distinct syndromes **except** that the full interval occurs h−t+1 times if t<h. For t=1 all h participating fine slots alias with the only active coarse slot. For t=0 no flip in that strand is detected. Different residue strands have disjoint checks and cannot alias at nonzero syndrome.

In the adjacent-dyadic case h=2 with t≥2, every interior fine report is uniquely locatable, and exactly the two coarse/fine end pairs are ambiguous among the nonzero syndromes. This separates a repairable interior from an unprotected seam, even though the clean rank is already known.

The [fixed-site guard recognition problem](https://github.com/eliottcassidy2000/math/blob/bdf395aa4499b5d5a02e4b29c20604a972f007c7/research/gilbreath-frozen-30-guard-optimal-adaptive-six-read-recognition.md) and [marked additive-bank cycle search](https://github.com/eliottcassidy2000/math/blob/5e508290d70aaa5b721c8582b25b621588f8d44d/research/ramanujan-frobenius-adaptive-theta-power-bank.md) share the same distinction: check count is not the fault distance of the actual physical slots. The [shifted two-band graph theorem](https://github.com/eliottcassidy2000/math/blob/352f1bf69e50ccab7b1fc1aa98d0f0c13145135e/research/ramanujan-gilbreath-two-dyadic-bands-exact-overlap-rank.md) allows different starting ranges instead; the interval syndrome census above uses a common range.
